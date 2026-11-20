# MetaDraw Agent MCP

`MetaDrawAgentMcp` is a local stdio MCP server that exposes a running MetaMorpheus
MetaDraw window to a local MCP client such as OpenCode. It forwards each request to
one specific MetaDraw window over a per-window Windows named pipe and returns a
compact status/state result.

The server is local only. It opens no TCP port, makes no network calls, and deletes
no source files.

## How it works

- `MetaDrawAgentMcp` is an MCP server on stdin/stdout. Protocol output is written to
  stdout; host and MCP logs are written to stderr.
- Every open MetaDraw window creates one `MetaDrawAgentActions` instance and one
  `MetaDrawPipeServer`, and registers itself as
  `%LOCALAPPDATA%\MetaMorpheus\AgentDraw\instances\<instanceId>.json`.
- The registry entry records the dashed GUID `instanceId`, pipe name, process id,
  process start time, protocol version, and window title.
- Each tool except `list_instances` requires the dashed GUID `instanceId`.
- Discovery is performed per call and includes a live handshake. A request is never
  silently redirected to another window.

Two MetaDraw windows opened from the same MetaMorpheus process share that process's
static `MetaDrawSettings`, so `set_filters` is process-wide. Two windows opened from
separate MetaMorpheus processes have separate settings.

## Prerequisites

- Windows with .NET 10 SDK (build) and the .NET 10 Desktop Runtime (GUI).
- A MetaMorpheus GUI built from this branch, so each MetaDraw window contains the
  agent bridge.
- A local MCP client that supports stdio MCP servers, such as OpenCode 1.18.33 or
  later.

## Build

From the repository root:

```powershell
dotnet build .\MetaMorpheus\MetaDrawAgentMcp\MetaDrawAgentMcp.csproj -c Release
dotnet build .\MetaMorpheus\GUI\GUI.csproj -c Release
```

Expected outputs:

- `MetaMorpheus\MetaDrawAgentMcp\bin\Release\net10.0-windows\MetaDrawAgentMcp.dll`
- `MetaMorpheus\GUI\bin\Release\net10.0-windows\MetaMorpheusGUI.exe`

The GUI must be rebuilt after bridge changes. An older GUI without the bridge opens
MetaDraw windows normally but registers no instance, so `list_instances` stays empty.

## Launch MetaDraw windows

Start the rebuilt GUI:

```powershell
.\MetaMorpheus\GUI\bin\Release\net10.0-windows\MetaMorpheusGUI.exe
```

To open a MetaDraw window, select the **Visualize** tab in the left tab strip. Each
selection opens a new MetaDraw window. To open a second independent window, select a
different tab and then select **Visualize** again. Each window registers a different
`instanceId` and pipe.

Add data either through the MetaDraw UI or with `add_files` and `load_files`. A small
validated fixture pair in this repository is:

- `MetaMorpheus\Test\TestData\InternalTest.mgf`
- `MetaMorpheus\Test\TestData\SequenceCoverageTestPSM.psmtsv`

## OpenCode configuration

The repository-scoped configuration is `opencode.json` at the repository root:

```json
{
  "$schema": "https://opencode.ai/config.json",
  "mcp": {
    "metadraw": {
      "type": "local",
      "command": [
        "dotnet",
        "E:\\agentplayground\\metamoprheus\\MetaMorpheus\\MetaDrawAgentMcp\\bin\\Release\\net10.0-windows\\MetaDrawAgentMcp.dll"
      ],
      "cwd": "E:\\agentplayground\\metamoprheus",
      "enabled": true,
      "timeout": 180000
    }
  }
}
```

Configuration notes:

- `type` is `local`.
- `command` is an array: `dotnet` plus the absolute DLL path.
- `cwd` is the repository root. Relative tool paths resolve against it.
- `timeout` is in milliseconds. `180000` covers the bridge's 120-second loading
  timeout.
- Keep this entry repository-scoped. The server is intended for local use and does
  not require any user-global OpenCode configuration.
- Restart OpenCode after changing the configuration.

Once configured, ask the OpenCode agent to use the `metadraw` tools by name. For
example:

```text
Call list_instances on the metadraw MCP server, then call get_state for each id.
Call add_files for the first id with these two paths, then load_files.
Call try_display_psm with the exact identity shown in the tool reference.
```

Do not guess argument names. The compiled names are listed below.

## Response envelope

Successful calls return a normal MCP tool result whose structured content includes:

```json
{
  "status": "Ok",
  "message": "",
  "instanceId": "<dashed-guid>",
  "stateRevision": 3
}
```

Failures set the MCP `isError` flag and return a status code in the same shape, for
example:

```json
{
  "status": "StaleInstance",
  "message": "No live MetaDraw instance with id '<guid>' is registered.",
  "instanceId": "<dashed-guid>"
}
```

Possible status values:

`Ok`, `NotFound`, `StaleInstance`, `InvalidInput`, `Unsupported`, `Ambiguous`,
`FilteredOut`, `LoadFailed`, `Cancelled`, `Timeout`, `Internal`.

`Timeout` means the client did not receive a reply before the bridge request timeout.
The operation may still have been applied. Read `get_state` before retrying.

## Tool reference

### `list_instances`

Arguments: none.

Lists live MetaDraw windows. Each entry contains `instanceId`, `title`, `processId`,
`pipeName`, `protocolVersion`, `processStartTimeUtc`, and a compact `state` object.
If a registry entry is stale, the entry may still appear with `state: null` and a
`stateError`; the state is never fabricated.

### `get_state`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the MetaDraw window. |

Performs live discovery/handshake for that instance, then returns:

```json
{
  "title": "MetaDraw: version ...",
  "state": {
    "title": "MetaDraw: version ...",
    "queuedFiles": [],
    "loadedFiles": [],
    "activeTab": "PsmAnnotation",
    "selected": null,
    "filters": {
      "maxQValue": 0.5,
      "includeDecoys": false,
      "includeContaminants": true,
      "includeAmbiguous": false,
      "scope": "process"
    },
    "stateRevision": 0
  },
  "stateRevision": 0
}
```

A missing live target returns `StaleInstance` without forwarding to another window.

### `add_files`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `paths` | string array | yes | Existing local file paths or Bruker `.d` directories. |

Queues files in the window. The whole batch is validated before anything is sent.
One nonexistent or unsupported path rejects the whole batch. Queuing does not load.

Returns `files` entries with `path`, `kind`, `isQueued`, `isLoaded`, and `error`.

### `load_files`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `paths` | string array | no | Paths to load. Omit to load every queued path. |

When `paths` is omitted, the server reads `queuedFiles` from `get_state` and forwards
that explicit list. An empty queue returns `InvalidInput`. When explicit paths are
provided, the GUI bridge queues paths that are not already known before loading.
Loading is bounded by the bridge's 120-second loading timeout.

### `unload_files`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `paths` | string array | yes | Queued or loaded paths to unload. |

Unloads the paths from the window and reloads the remaining files. This is an
in-memory operation only. **It never deletes a source file.** A path that is neither
queued nor loaded makes the batch return `NotFound`.

### `try_display_psm`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `resultFilePath` | string | yes | Existing source result TSV path. |
| `fileName` | string | yes | Source file name without extension, as recorded in the PSM row. This is not the result TSV name. |
| `scanNumber` | integer | yes | One-based MS2 scan number. |
| `fullSequence` | string | yes | Full sequence including modification notation, exactly as recorded. |
| `precursorCharge` | integer | yes | Precursor charge. |

The match is exact on source path, `fileName`, scan, full sequence, and charge. The
PSM must also be in the current filtered list. The tool selects one PSM and returns
its identity; it never returns a PSM collection.

Example using the checked-in fixture:

```json
{
  "instanceId": "6ee26b94-de27-4aad-91ae-60e665b5d884",
  "resultFilePath": "E:\\agentplayground\\metamoprheus\\MetaMorpheus\\Test\\TestData\\SequenceCoverageTestPSM.psmtsv",
  "fileName": "InternalTest",
  "scanNumber": 1,
  "fullSequence": "[Common Biological:Acetylation on X]SDKPDM[Common Variable:Oxidation on M]AEIEKFDKSKLKKTETQEKNPLPSKETIEQEKQAGES",
  "precursorCharge": 6
}
```

Successful response shape:

```json
{
  "status": "Ok",
  "message": "",
  "instanceId": "6ee26b94-de27-4aad-91ae-60e665b5d884",
  "activeTab": "PsmAnnotation",
  "selected": {
    "resultFilePath": "E:\\agentplayground\\metamoprheus\\MetaMorpheus\\Test\\TestData\\SequenceCoverageTestPSM.psmtsv",
    "fileName": "InternalTest",
    "scanNumber": 1,
    "fullSequence": "[Common Biological:Acetylation on X]SDKPDM[Common Variable:Oxidation on M]AEIEKFDKSKLKKTETQEKNPLPSKETIEQEKQAGES",
    "precursorCharge": 6
  },
  "stateRevision": 4
}
```

Interpretation:

- `Ok`: the exact PSM was selected and MetaDraw switched to `PsmAnnotation`.
- `NotFound`: no loaded PSM matched all fields.
- `Ambiguous`: more than one loaded PSM matched the exact identity.
- `FilteredOut`: the matching PSM exists but current filters hide it.
- `Timeout`: the reply did not arrive before the bridge request timeout. Verify the
  resulting state with `get_state`; the selection may already be applied.

`fileName` is the spectrum/source name on the PSM row, for example `InternalTest` or
`sliced_b6`. It is not `SequenceCoverageTestPSM` and not `XCorrSearchTest_AllPSMs`.

### `select_tab`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `tab` | string | yes | One of the tab names below. |

Accepted names are case-insensitive:

`PsmAnnotation`, `DataVisualization`, `ProteinCoverage`, `ChimeraAnalysis`,
`DeconvolutionExploration`, `ChildScan`, `ParentChildScan`, `SequenceCoverage`.

`ChildScan`, `ParentChildScan`, and `SequenceCoverage` select the inner tabs inside
PSM Annotation. The other names select top-level tabs. The returned `tab` value is the
canonical enum name.

### `select_decon_scan`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `spectraFile` | string | yes | Existing spectra file path or Bruker `.d` directory. |
| `scanNumber` | integer | yes | One-based scan number. |

Selects the loaded deconvolution file/scan and switches to
`DeconvolutionExploration`. The data must already be loaded and populated in that
window.

### `select_chimera_group`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |
| `spectraFile` | string | yes | Existing spectra file path or Bruker `.d` directory. |
| `ms1Scan` | integer | yes | One-based MS1 scan number. |
| `ms2Scan` | integer | yes | One-based MS2 scan number. |

Selects one loaded chimera group and switches to `ChimeraAnalysis`. The chimera data
must already be populated.

### `get_filters`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the target window. |

Returns the process-global filter snapshot and the window's state revision.

### `set_filters`

Arguments:

| Name | Type | Required | Meaning |
| --- | --- | --- | --- |
| `instanceId` | string | yes | Dashed GUID of the window receiving the request. |
| `maxQValue` | number | yes | Finite value between 0 and 1. |
| `includeDecoys` | boolean | yes | Include decoy PSMs. |
| `includeContaminants` | boolean | yes | Include contaminant PSMs. |
| `includeAmbiguous` | boolean | yes | Include ambiguous PSMs. |

`MetaDrawSettings` is static, so this changes **every live MetaDraw window in the same
MetaMorpheus process**. The response includes:

- `processGlobalWarning: true`
- `affectedInstanceIds`: live instances in the same process
- `affectedInstancesComplete`: whether that list could be completed

An out-of-range or non-finite q-value returns `InvalidInput`. The two ambiguity values
map to the existing MetaDraw filter semantics (`No Filter` when included, `1` when not).

## Limitations and known issues

- **No bulk PSM API.** The MCP exposes no PSM search, list, pagination, export, or
  arbitrary query. The calling agent must read the TSV file itself to choose a PSM,
  then pass the exact identity to `try_display_psm`.
- **Exact identity only.** Duplicate rows with the same path/file/scan/sequence/charge
  return `Ambiguous`; hidden rows return `FilteredOut`.
- **No deletion.** `unload_files` removes in-memory state only. Source files are never
  deleted.
- **No network listener.** The transport is stdio plus per-window named pipes under the
  current user's profile.
- **No automatic retry or redirect.** A stale target returns `StaleInstance`; the
  caller must call `list_instances` again.
- **Timeouts must be checked with `get_state`.** A client-side timeout can occur after
  a slow UI mutation has applied. Use `get_state` before retrying. Drawing failures
  from `try_display_psm` return an `Internal` response rather than opening a dialog.
- **Process scope.** Two windows in one MetaMorpheus process share `MetaDrawSettings`.
  Separate MetaMorpheus processes do not.
- **Data-dependent tab tools.** `select_decon_scan` and `select_chimera_group` only
  work when the corresponding data is loaded and populated.
- **Title is informational.** Window titles are version strings and are not unique
  identifiers. Use `instanceId`.
- **Result format coverage.** The validated result-file path is `.psmtsv`. Other
  result extensions accepted by the core loader were not exercised by the two-window
  smoke.

## Troubleshooting

- `list_instances` returns `instances: []`: no MetaDraw window is open, the GUI was
  built before the agent bridge existed, or the window is in another user profile.
- `StaleInstance`: the window closed or its process died. Call `list_instances` again.
- `NotFound` from `try_display_psm`: check `resultFilePath`, the PSM row's source
  `fileName`, scan number, exact `fullSequence`, and charge.
- `Ambiguous`: the source file contains duplicate identities; filter or choose a
  different PSM.
- `FilteredOut`: call `get_filters` and relax the relevant filter, or choose a PSM that
  passes the current filter.
- `LoadFailed`: one or more files failed to load. Check the file types and the MCP
  server's stderr log.
- `Timeout`: re-read `get_state` before retrying. Do not assume the mutation was
  rejected.

## Validation status (2026-11-19)

Factual results from the Task 7 validation:

- Root `opencode.json` exists, is valid JSON, and has one `metadraw` local entry with
  `timeout: 180000`.
- The referenced DLL exists at
  `MetaMorpheus\MetaDrawAgentMcp\bin\Release\net10.0-windows\MetaDrawAgentMcp.dll`.
- A direct stdio session returned `initialize` and `tools/list` responses with exactly
  the eleven tools above. `list_instances` returned `{"instances":[]}` with no windows,
  and `get_state` for a nonexistent id returned `StaleInstance`.
- Two MetaDraw windows were opened from one rebuilt GUI. The registry contained two
  entries with the same `processId` and distinct `instanceId`/pipe names.
  `list_instances` returned both with independent state.
- `add_files` and `load_files` succeeded on one window with the `InternalTest` fixture.
  The second window stayed at empty state.
- `try_display_psm` selected the exact PSM (visible in the following `get_state`) but
  the tool returned `Timeout` because the selection/render exceeded the 10-second pipe
  request timeout. Subsequent mutating calls on that window timed out while the
  window's mutation gate was held.
- `select_tab` succeeded on the second window. `unload_files` returned `NotFound` for
  an unloaded path on the second window as expected.
- `set_filters` applied the mutation (`mutationApplied: true`) but its follow-up state
  read timed out; the GUI UI thread then stopped responding to UI Automation for both
  windows. The GUI had to be terminated. The unload-while-files-remain scenario and
  the close-one-of-two stale-recovery scenario were therefore not completed.
- `opencode mcp list` timed out after 90 seconds with empty stdout. A single retry with
  `--pure` timed out after 90 seconds with only the `MCP Servers` table header. The
  installed global OpenCode configuration also declares `serena`, `context7`, and
  `git_helper`. OpenCode merges global and project configuration and `mcp list` has no
  per-server filter, so those global servers are plausible stall points (inference;
  exactly which server stalls was not proven). The local `metadraw` server itself
  answered `initialize` and `tools/list` directly.

Post-fix direct MCP tool-session validation (not a claim of OpenCode CLI success) also
observed the inherited two-window pair `06ae9788-2dfb-4d10-94bc-b3ded3486bde` (A) and
`fca259e9-ce69-4eef-8e8d-e864764ad3fa` (B), both under GUI PID 123740:

- `list_instances` and `get_state` returned `Ok` for both; A and B initially had empty,
  independent state.
- A `add_files` returned `Ok` for `InternalTest.mgf` and
  `SequenceCoverageTestPSM.psmtsv`; the following `load_files` wrapper returned
  `Cancelled`, but `get_state` immediately showed both files loaded and revision 3.
- The exact `try_display_psm` call's tool wrapper was aborted, not an `Ok` response.
  A follow-up `get_state` proved the exact selection was applied at revision 4.
  A subsequent `select_tab DataVisualization` returned `Ok` (revision 6), and B's
  `get_state` remained `Ok` and empty.
- One `set_filters` mutation returned `Ok` with `processGlobalWarning=true` and both
  affected instance IDs. `get_filters` returned the new `maxQValue=0.4` for both A
  and B, proving the process-global refresh while both windows remained responsive.
- `unload_files` on A returned `Ok` for exactly the two loaded fixture paths and left
  A's in-memory selection intact. Both fixture files remained present with unchanged
  SHA256 values (MGF `CD76B4AD66D46F2B3F6138FB1BDCA6B1DE12A882AB807E098CF45A1B5D882932`;
  PSMTSV `412D8B5F791B9DC99C388BDCD5779A25A88EBCDAAD75D9C39498750106CE0C6A`).
- A was closed gracefully; `get_state(A)` returned `StaleInstance`, while B remained
  listed and responsive. B was then closed during cleanup; the GUI process was
  terminated only after both windows were closed.

In a later live tool session, `add_files`, `load_files`, and `try_display_psm`
each returned `Ok` against the rebuilt GUI. The display reply contained the exact
fixture identity, `PsmAnnotation`, and revision 4. `opencode mcp list` printed
`metadraw connected`, but did not exit within the time limit. A separate
`opencode run` produced no MCP tool events, so the standalone CLI scenario remains
**UNVERIFIED/BLOCKED**. Evidence is in `.omo/evidence/task-7-opencode.txt` and
`.omo/evidence/task-7-opencode-error.txt`.
