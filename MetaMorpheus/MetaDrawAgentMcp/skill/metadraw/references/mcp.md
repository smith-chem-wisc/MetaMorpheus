# MetaDraw over MCP

Running `metadraw.exe` with no arguments serves the same operations as MCP tools. Everything in SKILL.md about
choosing the row, finding the spectra file, filters and reporting applies unchanged. Only the mechanics differ.

## No MCP tool opens a window

`list_instances` returns an empty list when MetaDraw is not running, and no MCP tool can start it. Open the
first window with the CLI (`metadraw show ...`, SKILL.md section 2), or ask the user to open MetaDraw. After
that the MCP tools can drive it.

## Call order

1. `list_instances` gives each live window's `instanceId` and a state snapshot. Every other tool takes
   `instanceId`. With several windows, pick the one whose loaded files include your result table.
2. `add_files(instanceId, paths)` with the spectra file and the result table.
3. `load_files(instanceId)` loads everything queued.
4. `try_display_psm(instanceId, resultFilePath, fileName, scanNumber, fullSequence, precursorCharge)`.
   `fileName` is the row's `File Name` value (no extension). The reply reports the selected PSM.
5. Optional: `select_tab`, `select_chimera_group`, `select_decon_scan`, `get_filters`, `set_filters`,
   `get_state`, `unload_files`.

Skip steps 2 and 3 when `list_instances` or `get_state` shows the files already loaded.

## Differences from the CLI

- `set_filters` requires all four values as typed parameters, so nothing is reset by omission. Still read
  `get_filters` first and change only the one that hides the PSM.
- Results come back as structured tool output; there are no exit codes. A `FilteredOut`, `NotFound` or
  `Ambiguous` status means the same as in the SKILL.md exit-code table.
- No JSON quoting concerns.
