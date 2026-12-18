---
name: data-release
description: Use after a data-release workflow run (draft data release): the checks to look at and report to the user.
---

After a data-release run, look at the merge job's "Check splign alignments" step (`gh run view <run-id> --log | grep "WARNING: GRCh"`). If it warns that RefSeq versions with no chromosome alignment were not given to splign, tell the user how many, and ask whether to regenerate the splign alignments (`docs/splign_alignments.md`).
