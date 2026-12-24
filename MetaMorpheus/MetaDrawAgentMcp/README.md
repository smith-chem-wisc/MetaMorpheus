# MetaDraw agent interface

`metadraw.exe` is one executable with two entry points:

- **CLI:** pass a command such as `show` or `list`. `show` starts MetaDraw by itself if no window is open, loads the result and spectra files, and displays one exact PSM. The normal MetaMorpheus main window is not required.
- **MCP:** start it without arguments. OpenCode or another MCP client owns the stdio process and gets the existing visualization tools. MCP is optional for CLI use.

Both use the same current-user Windows named-pipe protocol and per-window registry (`%LOCALAPPDATA%\MetaMorpheus\AgentDraw\instances`). They can address windows in other processes on the same interactive desktop. Closing the CLI does not close MetaDraw. Closing a MetaDraw window removes its endpoint.

## What an open MetaDraw window exposes

Every MetaDraw window starts this bridge when it opens. That includes a window opened from the MetaMorpheus main window, not only one that `metadraw` started, and there is no setting that turns it off. While the window is open:

- **Who can reach it:** any program running under the same Windows account, with no further sign-in. The named pipe admits that account only and the registry folder is in that account's profile. Nothing listens on the network, and other accounts on the machine cannot connect.
- **What such a program can read:** which MetaDraw windows are open (instance id, title, process id) and, for each, its state: the full paths of the loaded and queued files, the active tab, the filters, and the selected PSM (result file, spectra file name, scan, full sequence, charge).
- **What it can change:** which files are queued and loaded, which PSM, tab, scan or chimera group is shown, and the filters. Filters apply to every MetaDraw window of that MetaMorpheus process.
- **What it cannot do:** the bridge has no method that writes, moves or deletes a file. `unload_files` only drops what the window holds in memory.

If the bridge cannot start, for example because the registry folder cannot be written, MetaDraw opens and works without it. That window is not listed, and `show` reports a timeout that names the folder.

## Installed copy

The MetaMorpheus installer puts `metadraw.exe` beside `MetaMorpheusGUI.exe`, in `C:\Program Files\MetaMorpheus\metadraw.exe`. It finds the installed GUI there without any setup. Add `C:\Program Files\MetaMorpheus` to your PATH for the short `metadraw` command, or call the full path.

## Build and run from source

```powershell
dotnet build MetaMorpheus/MetaDrawAgentMcp/MetaDrawAgentMcp.csproj -c Release
dotnet build MetaMorpheus/GUI/GUI.csproj -c Release
```

Call the resulting `MetaMorpheus/MetaDrawAgentMcp/bin/Release/net10.0-windows/metadraw.exe` from **any working directory**. Add that directory to your PATH for the short `metadraw` command. If the GUI isn't installed alongside the CLI, set `METAMORPHEUS_GUI_PATH` to `MetaMorpheusGUI.exe`; the CLI also finds a sibling GUI build when running from this source tree, trying its own build configuration first (a Debug `metadraw.exe` starts the Debug GUI). Launching UI requires an interactive Windows desktop session.

```powershell
metadraw list --json
metadraw show "C:\data\AllPSMs.psmtsv" --scan 42 --sequence "PEPTIDE" --charge 2 --json
metadraw show "C:\data\AllPSMs.psmtsv" --scan 42 --sequence "PEPTIDE" --charge 2 --spectra "D:\raw\sample.mzML" --new-window --json
metadraw state --instance <id> --json
metadraw call select_tab --instance <id> --args '{\"tab\":\"DeconvolutionExploration\"}' --json
```

The `\"` in `--args` is for Windows PowerShell 5.1, which strips unescaped inner double quotes before the program sees them. From bash, write the JSON plainly inside single quotes: `--args '{"tab":"DeconvolutionExploration"}'`.

`show` resolves the spectra name from the result row (File Name or File Name Only, Scan Number or MS2 Scan Number, Full Sequence, Precursor Charge). It looks for a matching spectra file beside the result table; use `--spectra` when it is elsewhere. Use `--file-name` if the result table cannot supply the name. `show` reuses the sole running window, starts a new one when none is available or `--new-window` is supplied, and asks for `--instance` when several are open. Files already loaded are not reloaded. `call` accepts the existing bridge method and JSON arguments for advanced operations (`add_files`, `load_files`, `unload_files`, `try_display_psm`, `select_tab`, `select_decon_scan`, `select_chimera_group`, `get_filters`, `set_filters`). `unload_files` removes in-memory state only; it never deletes source data. Filters are process-global for windows in the same MetaMorpheus process.

The CLI prints JSON with `--json` and exits with 0 on success; errors have nonzero codes (2 invalid input, 3 not found, 4 ambiguous, 5 filtered out, 6 stale instance, 7 load failure, 8 timeout, 9 internal, 10 unsupported, 11 cancelled). A load succeeds when the requested files are loaded; anything the window noted along the way, such as PSMs skipped because their spectra file was not given, comes back as `message`. `get_filters` reports what MetaDraw applies now, including changes made in its settings window; `ambiguityFilter` is the ambiguity level in use and is reported only, while `includeAmbiguous` is true when that level is "No Filter". One window is started per new GUI process; closing its last window ends that process.

## Optional OpenCode MCP integration

If you prefer discoverable typed tools over shell commands, add a **user-global** entry to `~/.config/opencode/opencode.json`. The path below is the installed copy; for a source build, use the `bin\Release` path above instead:

```json
{
  "mcp": {
    "metadraw": {
      "type": "local",
      "command": ["C:\\Program Files\\MetaMorpheus\\metadraw.exe"],
      "enabled": true,
      "timeout": 180000
    }
  }
}
```

Merge this entry into existing config rather than replacing other settings. Without arguments, the executable serves MCP over stdio (stdout reserved for protocol, logs to stderr). A workspace-local config or a running MetaMorpheus window is **not** required for CLI use. The MCP tools provide per-window state, file management, exact PSM selection, tabs, scan/chimera choices, and filters; there is no bulk result-mining tool. CLI `show` is the one-call launch-and-display path.

## Skill for coding agents

`skill/metadraw/` is an agent skill (a `SKILL.md` with one reference file) that teaches a model to use this tool: how to pick the PSM row from a result table, where MetaMorpheus records the spectra file path, which window a command acts on, how to write `--args` JSON from bash and PowerShell, and what each exit code calls for. An agent that only has `metadraw --help` reaches the same result by trial and error; with the skill it gets there without failed calls.

To install it for Claude Code, copy the folder into your skills directory:

```powershell
Copy-Item -Recurse MetaMorpheus\MetaDrawAgentMcp\skill\metadraw "$env:USERPROFILE\.claude\skills\metadraw"
```

Other agents that read `SKILL.md` folders can use the same copy. The skill covers the CLI and, in `references/mcp.md`, the MCP tools.
