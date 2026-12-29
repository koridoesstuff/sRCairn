# srCairn — Galaxy tool wrappers

Four tools, matching the four subcommands. They chain in a Galaxy workflow:

    collapse  ->  (align the unique FASTA)  ->  group  ->  flag
                                                  |
                                                  +----->  check

| file | tool | outputs |
|---|---|---|
| srcairn_collapse.xml | srCairn collapse | collapsed.fasta, collapsed_counts.tsv |
| srcairn_group.xml | srCairn group | groups.gtf, groups_counts.tsv, groups_members.tsv |
| srcairn_flag.xml | srCairn flag | flagged_flagged.tsv |
| srcairn_check.xml | srCairn check | a text report |

## Why this is easy to install

`srcairn.py` imports only the Python standard library — `argparse`, `sys`,
`collections`. There is no conda recipe to maintain and nothing to resolve. The only
requirement is Python 3.

## Local install

Copy this folder into the Galaxy tools directory and add the four XML files to
`config/tool_conf.xml`, then restart Galaxy. `srcairn.py` must sit beside the
XML files: the wrappers call it through `$__tool_directory__`.

## Status

Verified: all five XML files parse; every flag the wrappers pass exists in the script;
the output filenames in `from_work_dir` match what the script writes, confirmed by
running collapse and flag end to end.

Not yet done: `<tests>` blocks with test data, and installation on a live Galaxy. Both
are needed before a Toolshed submission. Submission should wait until the version
matches the one reported in the paper.
