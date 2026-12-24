//! Shared utilities used by the `counting`, `normalize` and `annotation` modules.
//!
//! This module provides reusable infrastructure that is not tied to any
//! specific analysis mode. Domain-specific logic stays in its respective
//! module.
//!
//! ## Submodules
//!
//! - [`fragment`] — Fragment evidence tracking, QNAME hashing, insert size
//! - [`stats`] — Statistical tests (Fisher's exact, strand bias)
//! - [`bam_utils`] — BAM utility functions (quality helpers, position lookup)
//! - [`filters`] — Configurable BAM read filters (duplicate, secondary, MAPQ)
//! - [`baq`] — Base Alignment Quality heuristic (Li 2011)
//! - [`contig`] — Cross-source chromosome-name normalization
//! - [`run_cache`] — Once-per-run cache for the GTF index and the RNA editing database

pub mod fragment;
pub mod stats;
pub mod bam_utils;
pub mod filters;
pub mod baq;
pub mod contig;
pub mod run_cache;

use std::io;
use std::thread::JoinHandle;

/// Resolve the worker-thread budget for one gbcms invocation.
///
/// `--threads` is the **total** thread budget for a single sample/process. Multi-sample
/// parallelism is provided by Nextflow, which runs gbcms as one of many concurrent
/// processes each pinned to `task.cpus` — so every parallel section here must stay
/// *within* this budget rather than grabbing all node cores. All rayon pools are sized
/// from this value; any future htslib decode threads must **subdivide** it, never add
/// to it.
///
/// Guards a rayon foot-gun: `ThreadPoolBuilder::num_threads(0)` is interpreted as "use
/// all logical cores", which would silently oversubscribe a small SLURM allocation. A
/// request of 0 is coerced to 1 with a warning (never silently).
pub fn resolve_thread_budget(requested: usize) -> usize {
    if requested == 0 {
        log::warn!("threads budget of 0 is invalid (rayon would grab all cores); using 1 instead");
        1
    } else {
        requested
    }
}

/// A rayon pool whose workers have ended when it is dropped.
///
/// Rayon's own pool tells its workers to stop and does not wait, so a worker can still release
/// its thread-locals (the allocator's part of the thread among them) while the process ends.
/// Every pool of the engine is a `JoinedPool`; `clippy.toml` refuses rayon's own builders.
///
/// Drop it without the GIL (inside `py.detach`): a worker that logs takes the GIL, so a wait
/// that holds it could never end.
pub struct JoinedPool {
    pool: Option<rayon::ThreadPool>,
    workers: Vec<JoinHandle<()>>,
}

impl JoinedPool {
    /// Run `op` in the pool, as [`rayon::ThreadPool::install`] does.
    pub fn install<R: Send>(&self, op: impl FnOnce() -> R + Send) -> R {
        self.pool.as_ref().expect("the pool lives until its owner is dropped").install(op)
    }
}

impl Drop for JoinedPool {
    fn drop(&mut self) {
        // First the pool, which tells the workers to stop; then the wait. A thread is joined
        // only after its thread-locals are released. A worker's panic reached `install`.
        drop(self.pool.take());
        for worker in self.workers.drain(..) {
            let _ = worker.join();
        }
    }
}

/// A [`JoinedPool`] of `threads` workers, each started as rayon starts its own.
pub fn joined_pool(threads: usize) -> Result<JoinedPool, rayon::ThreadPoolBuildError> {
    joined_pool_with(threads, spawn_worker)
}

/// [`joined_pool`] with the function that starts a worker.
fn joined_pool_with(
    threads: usize,
    mut spawn: impl FnMut(rayon::ThreadBuilder) -> io::Result<JoinHandle<()>>,
) -> Result<JoinedPool, rayon::ThreadPoolBuildError> {
    // No room is reserved for `threads` handles: rayon caps the number, the caller may not.
    let mut joined = JoinedPool { pool: None, workers: Vec::new() };
    // When a worker cannot start, rayon tells the ones before it to stop and gives the error;
    // `joined` is dropped on that path too and waits for them. They never had a job, so they
    // log nothing, and this wait is safe with the GIL held.
    #[expect(clippy::disallowed_methods, reason = "the one place that keeps the workers' handles")]
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .spawn_handler(|worker| {
            joined.workers.push(spawn(worker)?);
            Ok(())
        })
        .build()?;
    joined.pool = Some(pool);
    Ok(joined)
}

/// Start one worker with the name and stack size rayon gives it. A scoped thread would not do:
/// a scope's end does not wait for its threads' thread-locals.
fn spawn_worker(worker: rayon::ThreadBuilder) -> io::Result<JoinHandle<()>> {
    let mut thread = std::thread::Builder::new();
    if let Some(name) = worker.name() {
        thread = thread.name(name.to_owned());
    }
    if let Some(stack_size) = worker.stack_size() {
        thread = thread.stack_size(stack_size);
    }
    thread.spawn(|| worker.run())
}

#[cfg(test)]
mod tests {
    use super::{joined_pool, joined_pool_with, resolve_thread_budget};
    use std::io;
    use std::sync::atomic::{AtomicUsize, Ordering::SeqCst};

    /// The workers that have ended, their thread-locals released too.
    static ENDED: AtomicUsize = AtomicUsize::new(0);

    /// A thread-local whose release takes a while, as an allocator's per-thread part may. The
    /// release cannot wait for the pool's end (that waits for the release), so it takes a fixed
    /// time: a pool that does not wait passes only if the test stalls that long just after it.
    struct SlowRelease;

    impl Drop for SlowRelease {
        fn drop(&mut self) {
            std::thread::sleep(std::time::Duration::from_millis(100));
            ENDED.fetch_add(1, SeqCst);
        }
    }

    thread_local! {
        static LOCAL: SlowRelease = const { SlowRelease };
    }

    /// Take the thread-local on every worker (a `par_iter` reaches only some of them).
    fn take_on_every_worker() {
        rayon::broadcast(|_| LOCAL.with(|_| ()));
    }

    /// No worker of ours may still run when the pool's owner goes on: the process may be
    /// ending. One test, because the counter is shared.
    #[test]
    fn a_pools_workers_have_ended_when_it_is_dropped() {
        for threads in [1, 8] {
            ENDED.store(0, SeqCst);
            let pool = joined_pool(threads).unwrap();
            assert_eq!(pool.install(rayon::current_num_threads), threads);
            pool.install(take_on_every_worker);
            assert_eq!(ENDED.load(SeqCst), 0, "{threads} threads: the pool still runs");
            drop(pool);
            assert_eq!(ENDED.load(SeqCst), threads, "{threads} threads, after the pool");

            ENDED.store(0, SeqCst);
            let panicked = std::panic::catch_unwind(|| {
                let pool = joined_pool(threads).unwrap();
                pool.install(|| {
                    take_on_every_worker();
                    panic!("a bin's panic");
                })
            });
            assert!(panicked.is_err());
            assert_eq!(ENDED.load(SeqCst), threads, "{threads} threads, after a panic");
        }

        // thread 5 of 8 cannot start: the 5 before it have ended when the error returns
        ENDED.store(0, SeqCst);
        let failed = joined_pool_with(8, |worker| {
            if worker.index() == 5 {
                return Err(io::Error::other("no thread left"));
            }
            std::thread::Builder::new().spawn(|| {
                LOCAL.with(|_| ());
                worker.run()
            })
        });
        let error = failed.err().expect("a pool that cannot start its threads is an error");
        assert_eq!(error.to_string(), "no thread left");
        assert_eq!(ENDED.load(SeqCst), 5, "after a pool that failed half way");
    }

    // Every method `clippy.toml` refuses, named once and never run: when a path there no longer
    // matches, its expectation is not met and clippy fails (`build` has its own in
    // `joined_pool_with`).
    #[expect(clippy::disallowed_methods)]
    fn _build_global() {
        let _ = rayon::ThreadPoolBuilder::new().build_global();
    }

    #[expect(clippy::disallowed_methods)]
    fn _build_scoped() {
        let _ = rayon::ThreadPoolBuilder::new().build_scoped(|worker| worker.run(), |_| ());
    }

    #[expect(clippy::disallowed_methods)]
    fn _fetch_seq(fasta: &rust_htslib::faidx::Reader) {
        let _ = fasta.fetch_seq("chr", 0, 1);
    }

    #[expect(clippy::disallowed_methods)]
    fn _fetch_seq_string(fasta: &rust_htslib::faidx::Reader) {
        let _ = fasta.fetch_seq_string("chr", 0, 1);
    }

    #[test]
    fn test_resolve_thread_budget_guards_zero() {
        assert_eq!(resolve_thread_budget(0), 1, "0 must clamp to 1, not rayon's all-cores");
        assert_eq!(resolve_thread_budget(1), 1);
        assert_eq!(resolve_thread_budget(8), 8);
    }
}
