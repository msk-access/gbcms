---
description: gbcms security posture — destructive ops, secrets, outward-facing actions. Enforced by hooks, not the model's judgment.
alwaysApply: true
---

# Security Posture

A rule states intent; a **hook enforces it** (a rule in a config competes with the
model's habits and loses under load). The deterministic floor lives in
`.claude/hooks/` (AI layer) and `.githooks/` (tool-agnostic). See
`docs/harness/00-plan.md` and `.agents/skills/` for wiring.

## Destructive ops
- No `rm -rf` — narrow the target or use the session scratchpad. (Enforced:
  `.claude/hooks/block-rm-rf.py`.)
- No direct push to `main`; Git Flow is `feature/* → develop → main` via PR.
  (Enforced: `.claude/hooks/block-push-main.py` + `.githooks/pre-push`.)
- Ask before bulk/irreversible operations.

## Secrets
- Never commit secrets, API keys, credentials, or PHI/patient identifiers — this
  is a clinical-genomics tool; treat sample IDs and paths as sensitive.
- Keep keys in a secret manager, not in `.env` files or hardcoded in scripts.
  (Enforced: `.claude/hooks/block-env-edits.py`.)
- Every push is secret-scanned before it leaves the machine. (Enforced:
  `.githooks/pre-push` runs gitleaks.)
- Scan tracked **code and fixtures**, not only data files — secrets hide in test
  fixtures and hardcoded example lists.
- The pre-commit hook refuses data files outside `tests/testdata/`: parquet, BAM/CRAM
  and their indexes, TSV/CSV/MAF, `.dat`, and VCF/BCF/SAM/BED/FASTQ (`.fq`), plain or `.gz`/`.bgz`
  (a VCF's header and `#CHROM` line name the sample). It also refuses a staged
  `.agents/skills/*/SKILL.md` whose frontmatter does not parse (step 3), and a staged skill or
  rule that names code, a flag or a file that does not exist (step 3b).
- Test fixtures (`tests/testdata/`) are **synthetic**. The pre-commit hook lets data
  files in there only after scanning each staged one (decoded where binary or
  compressed, so a `.vcf.gz` header is read) for MSK
  sample, CMO and anonymized-BAM identifiers, under 2 MB; a slice of a real BAM
  never goes there, renamed or not — its reads are the patient's. (Enforced:
  `.githooks/pre-commit` step 1b.) The one other data-extension file it admits is
  `scripts/regression_panel/checkpoints.tsv` (commit SHAs and PR labels), only in
  `checkpoints.py`'s shape and with no identifier in it (step 1a).

## Tool output leaves the machine
Everything a tool prints, for the session and every agent, is sent to the model provider as part
of the conversation. The operator decided (2026-10-26, after asking what reaches the provider):
- **Patient BAM slices** (panel, ACCESS, WES, germline normals, the gate) are fine for testing,
  "as long as it's not used for anything downstream". The model-improvement setting is off. Report
  aggregates and allele shapes, never sample IDs or read names.
  - A read's content may be shown to evaluate a sample: its bases, qualities, CIGAR, flags and
    call. No identifier may: sample IDs, read names, BAM, run and folder names (operator
    2026-11-14: "i am ok with looking at reads to evaluate the samples , but not any of the ids").
    Positions may be shown too (operator 2026-11-14: "positions are fine too"). The sanitizer still
    filters every printed line for identifiers; where it also masks a position, that is allowed.
  - Whoever inspects patient reads (a probe, a trace filter, a read-by-read check) writes the
    sanitizer first and sends every printed line through it, so no output shows a sample ID or read
    name (positions are allowed since 2026-11-14), not even while debugging. Every brief that touches
    patient reads says so.
    (Operator 2026-10-29, after two agents printed patient positions and a read name.)
    A mask written on the spot (a `sed` on `read=`, a count of line prefixes) is not a sanitizer:
    patient log lines print only through the tested one, `~/test/gbcms/harness/plan670/judge680/rbr/san`.
    (2026-12-13: a prefix count printed the first fields of a read name, and a `read=[^ :]+` mask
    stopped at the name's first colon and printed the rest.)
  - The sanitizer covers stderr too. Libraries print file names (htslib's "index older than
    data" warning names the BAM, which is a sample ID); merge stderr into the filtered stream or
    send it to a file that never prints. (2026-10-30: an agent's tool output showed WES BAM names.)
  - Test the sanitizer on a made-up line holding each kind of identifier before it sees patient
    data. (2026-10-30: a masking command that did not mask printed five DMP BAM stems.)
  - Cut, trim or wrap a line only after the sanitizer, never before: a cut can end a path before the
    part the sanitizer matches. (2026-11-15: a log line cut to 200 characters ended inside a FORTE
    slice's path and printed one of its folder names; the sanitizer now masks every path under a
    folder of patient slices.)
  - Never list a patient folder (`ls`, `find`, `tree`, a glob echoed to the screen): its file and
    folder names are sample IDs. Take patient paths from the batch's manifest or the scorer's own
    index, inside a script whose output goes through the sanitizer. Every brief that touches
    patient files says so. (2026-11-03: a scorer's mistyped `ls` printed run folder names that held
    germline sample IDs.) The HPC copy-back lanes (`~/test/gbcms/harness/hpc/out/<label>/`) and
    their clones (`out_<label>/`, `across/`, `wes/`, `germ/`, `xdata/gatex/`) are patient folders
    too; a lane's copy command is in the ledger and `~/test/gbcms/harness/hpc/PLAN.md` §6.
    (2026-11-05: an `ls` of two lanes was refused before any output.) Every brief to an agent with a
    shell carries this rule and names the lanes, a code-only brief too: an agent may go looking for the
    files behind a measured fact. A brief that gives measured facts names their PHI-free summary file.
    (2026-11-16: a code-only agent listed `hpc/out/` and `hpc/out/m1profJ/` to find M2's numbers; no
    identifier was printed.)
- **cBioPortal study files** (`data_*.txt`, `meta_*.txt`, case lists: cohort-wide patient-level
  rows) stay on this machine: "I need you to only write scripts and run them here to understand
  and tease what can be used". Enforced by `.claude/hooks/protect-cbioportal.py`; the protected
  roots are in `~/.claude/protected-paths.txt`, outside the repo, built from a local search.
  - Never Read, cat, head, grep or awk a cBioPortal file, and never print its paths, rows, IDs,
    genes or positions.
  - The only console channel is the fixed summary script (schema and counts, small counts hidden):
    `python3 -I ~/test/gbcms/harness/cbio/cbio_summary.py --all`. It prints column names, row
    counts, fill rates, distinct counts, counts per value for a fixed set of categorical columns,
    and binned read counts. ID-like column names and values print hidden, and key-value files print
    their keys only. (2026-11-23: it printed a matrix file's column names, which are sample IDs;
    fixed and tested on made-up IDs.)
  - Anything finer: write a script and send all of its output (stdout and stderr) to a file under
    `~/test/gbcms/harness/cbio/out/`, no pipes or chains, then let the operator review it. Never
    read that directory with a tool. For GitHub text that names these files, use `--body-file`.
  - Brief every agent that touches SV inputs with this rule. Public format documentation (the
    cBioPortal file-format pages) is fine to read.
  - An audit on 2026-10-26, counts only, found no cBioPortal data row in this project's session
    transcripts.

## HPC (the model's use of SSH)
The operator opens the connection; the model only reuses it. The hook
`.claude/hooks/hpc-ssh-guard.py` enforces these rules (tests: `tests/test_hpc_ssh_guard.py`).
The hook is generic. The operator's own values (the host alias, the work, scratch and
read-only folders, the local folder for copies, the short and long partitions, the job-name
prefix) live only on their machine, in `~/.claude/hpc-guard.json`, and their login steps in
`~/.claude/rules/hpc.md`. Never commit them. `.claude/hooks/hpc-guard.example.json` shows the
format. Without a settings file the hook does nothing; a file that is present but unreadable or
incomplete denies every ssh, scp, rsync and sftp. Every list in the hook is an allow-list.
- **Login is the operator's.** The operator gets a Kerberos ticket (`kinit`), then opens the
  shared connection (`ssh -fN <alias>`). The model never runs `kinit` or `kdestroy`, never
  handles a password, and never closes the connection (`ssh -O exit` and `kdestroy` are the
  operator's off switches). When the ticket expires, the model asks the operator to renew it.
- **One host, no forwarding.** Only the configured alias, with options before it from a short
  list: `-a -x -T -n -q -k -4 -6 -C`, `-O check`, and `-o` settings that turn forwarding and
  Kerberos ticket delegation off, batch mode and timeouts. Every `ssh` runs with `-a -x`, and
  every `rsync` with `-e "ssh -a -x"` from the same list; `rsync` and `scp` options come from
  short lists too. No port forwarding, jump host, proxy command, other config, user or port,
  interactive shell or redirect.
- **Plain remote commands.** One line, with no variables, substitution, escapes, braces,
  redirects or control characters; commands joined by `&&`, `;` or `|` only and called by
  name, never by a path.
- **Set folders.** Work and write only in the configured work and scratch folders; read also
  in the read-only folders. Remote paths are absolute, with no `..` or `~`; a relative name
  needs a `cd` into those folders first, joined by `&&` (the remote shell starts in the home
  folder). Copies come back only to the configured local folder. Patient data moves only
  between HPC and this machine; reports hold aggregates only.
- **The login node is light.** Only job control (`sbatch`, `squeue`, `sacct`, `sinfo`,
  `scancel`), copies and reads run there. All work runs in SLURM jobs from a script in the
  work folder. A job of 3 hours or less runs on the short partition, a longer one on the long
  partition, and `sbatch` always states `--time`. Job names carry the prefix, an array runs at
  most 20 tasks at once (`%20`), and `scancel` works only by a prefixed name. No `--wrap`, no
  installs from the internet, no `sudo`, and no changes to dotfiles, crontab or modules.
- **Shared storage.** SLURM jobs may read the copies in the work folder in parallel. Clinical
  BAMs elsewhere are read one file at a time, by a reviewed job script.
- **Ask first, outside the work folders.** The hook marks every copy (`rsync`, `scp`), every read
  of a file or folder on HPC, and every `sbatch`, `scancel` and `mkdir` as "ask"; a hook's "ask"
  prompts the operator in every permission mode. The operator allows, without asking (2026-11-20:
  "auto run commands on hpc limited to the folders you work and operate on and ask for any thing
  else"), the commands whose paths stay inside the work folder and its temporary folder: reads of
  our files and logs, kit copies up, copy-backs of aggregates and sanitized logs, jobs that read
  and write only those folders, and unchanged reruns of approved jobs. The hook answers "allow" for
  these commands when the operator sets `allow_in_remote_roots: true` in the local settings. Patient
  data inside the work folders still asks: the local `ask_patterns` (regular expressions on the
  remote paths, for example the patient and production inputs and per-sample data files) keep a
  matching command at "ask", as do globs, recursive reads and recursive copies from HPC while any
  pattern is set. A job is allowed only with a working folder in the work folders (`--chdir`, or a
  `cd` into them before `sbatch`); without one it runs, and writes its default log, in the home
  folder. A copy that reads its file list from a file (`--files-from`) always asks.
  Copies between the work folders and this machine, in either direction, need no approval
  (2026-11-20; from patient runs only aggregates and sanitized logs come back); a copy that
  stays inside HPC (from a snapshot or another HPC folder into the work folders, or between HPC
  folders) waits for the operator's approval.
  Everything else waits for the operator's approval: a read or job outside those folders
  (clinical BAMs, shared resources, other projects, snapshots), a new kind of job that reads
  clinical BAMs, a download, a restore.
  Status queries (`squeue`, `sacct`, `sinfo`, `ssh -O check`) need none.
- **Never delete there.** No `rm`, `find -delete` or `rsync --delete`. The operator clears
  HPC files.
- **cBioPortal stays off HPC commands too.** Any command naming a cBioPortal path is denied.
- **One session drives it.** Only the main session runs HPC commands. Subagents write job
  scripts locally for review, and never wrap an HPC command in a shell or interpreter.
- **A guard, not a sandbox.** The hook reads the command line only. A command that names the
  HPC runs only through ssh, scp, rsync or a text tool such as grep, and no shell, interpreter
  or wrapper may run ssh, scp, rsync or sftp. A script file, a git remote set up earlier,
  another name for the login node, or a command built to hide its tool or host can still pass.
  So list every name of the login node in the settings (hpc_names), and run HPC commands
  directly.
- **A ledger.** Every submission goes in a local ledger in the harness (hpc/LEDGER.md): date,
  label, job IDs, partition, array size, inputs, outputs and state.

## Outward-facing actions
- **Ask before public.** The default destination for any artifact is private. A
  public host, a deploy, a published file — each needs explicit, per-artifact
  approval that names the destination. (Reflex: making a private repo public
  leaves pre-scrub secrets in git *history* — build a clean export, don't flip.)
- **No comms without approval** — no email/message/PR-to-public goes out without
  showing the draft and getting an explicit "send it."

## Injection is the real threat, not fat-fingering
With broad Bash + live web access, the realistic threat is an *injected*
instruction (web page, repo file, MCP response) chaining an allowed command into
exfiltration. Keep `curl`/`wget` off any blanket allowlist. (Defense-in-depth:
`.claude/hooks/injection-guard.py` asks on the anomalous remote-pipe / secret-exfil shapes.)
