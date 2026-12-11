# TODO: postOA.sh

Code changes to `postOA.sh` and its scripts, found in the documentation
audit for v1.0.0 (2026-11-29) and left out of that release because they
change code or need a rebuild. The docs of v1.0.0 describe the code as
it is. Remove an item when it is done.

No open items. The two items of the audit (the descriptions of four
dictionary columns, and the readers of the region tracks) were done on
branch `fix/postoa-01` and confirmed by the build of 2026-12-05
(`docs/prism_methods.md` sections 1.4 and 1.5).

## After any new item

- Run the checks in `CLAUDE.md` ("Checks after a change").
- `postOA.sh` step 4 (`checkSvCohort.R`) runs in the rebuild; it must
  pass.
- Add the change to `CHANGELOG.md` under the next version.
