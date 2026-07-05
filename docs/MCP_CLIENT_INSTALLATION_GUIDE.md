# Causal-MCP Installation Guide for Major Agent Clients

Version date: 2026-07-02

This guide explains how to install Causal-MCP and connect it to Claude Code, OpenAI Codex, Gemini CLI, Gemini Code Assist, and other MCP-compatible clients. The recommended integration is the local stdio MCP server:

- Python package: `mr-analysis-mcp`
- stdio MCP entry point: `python -m mr_analysis_mcp.server`
- installed console command: `mr-analysis-mcp`
- web/HTTP bridge command: `causal-mcp-http`

Use stdio for Claude Code, Codex and Gemini unless a client has been explicitly verified against this project's HTTP bridge. The stdio server is the most reliable route because it runs in the local Python environment and can access local caches, Rscript, plink2, OpenGWAS credentials and authorised QTL files.

## 1. Authoritative Client Documentation

This guide follows the current official client documentation:

- Claude Code MCP: `https://code.claude.com/docs/en/mcp`
- OpenAI Codex MCP: `https://developers.openai.com/codex/mcp`
- OpenAI Codex configuration: `https://developers.openai.com/codex/config-basic`
- Gemini CLI MCP: `https://google-gemini.github.io/gemini-cli/docs/tools/mcp-server.html`
- Gemini Code Assist MCP: `https://docs.cloud.google.com/gemini/docs/codeassist/use-agentic-chat-pair-programmer`

All of these clients can start a local MCP server through a command. Treat MCP servers as trusted local code: they may read files, run commands and access the network under the permissions of the client process.

## 2. Install Causal-MCP Locally

The examples below use the current repository path:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e ".[dev,benchmark]"
```

For routine use without benchmark dependencies:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e .
```

Run a small backend check before registering the server:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
.\.venv\Scripts\python.exe -m pytest tests\test_engine\test_data_layer.py tests\test_engine\test_server_bridge.py -q
```

Every client should eventually point to the same command:

```text
command = R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe
args    = -m mr_analysis_mcp.server
cwd     = R:\project\Mendelian_randomization\mr_platform
```

Do not assume the client will activate `.venv` for you. Use the absolute path to `.venv\Scripts\python.exe`.

### 2.1 macOS and Linux Paths

```bash
cd /path/to/Mendelian_randomization/mr_platform
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
pip install -e ".[dev,benchmark]"
```

The corresponding MCP server command is:

```text
command = /path/to/Mendelian_randomization/mr_platform/.venv/bin/python
args    = -m mr_analysis_mcp.server
cwd     = /path/to/Mendelian_randomization/mr_platform
```

## 3. Credentials and Environment Variables

Causal-MCP may use OpenGWAS, Synapse, R, plink2 and local caches. Follow these rules:

- Never write real tokens into shared project configuration files.
- Store private token files in git-ignored locations, such as `openGWAS_Token.txt` or `synapase_token.txt` in the project root.
- Prefer passing a token-file path rather than token text.
- Synapse credentials are mainly needed for controlled pQTL download scripts and should not be placed in shared MCP client configuration.

Recommended environment variables:

```text
OPENGWAS_JWT_FILE=R:\project\Mendelian_randomization\openGWAS_Token.txt
CAUSALMCP_RSCRIPT=D:\ProgramData\R-4.6.0\bin\Rscript.exe
PLINK2_BINARY=D:\tools\plink2\plink2.exe
```

If R or plink2 is not installed, omit `CAUSALMCP_RSCRIPT` and `PLINK2_BINARY`. Standard MR workflows, synthetic demonstrations and many unit tests can still run. R-dependent MR-PRESSO, R package cross-checks and strict LD workflows will be limited.

## 4. Claude Code

Claude Code can register a local stdio server with `claude mcp add`.

### 4.1 User-level Registration

```powershell
claude mcp add --transport stdio causal-mcp `
  --env OPENGWAS_JWT_FILE=R:\project\Mendelian_randomization\openGWAS_Token.txt `
  --env CAUSALMCP_RSCRIPT=D:\ProgramData\R-4.6.0\bin\Rscript.exe `
  -- "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe" -m mr_analysis_mcp.server
```

Notes:

- `causal-mcp` is the server name shown inside Claude Code.
- Everything after `--` is the actual server command.
- Remove the `CAUSALMCP_RSCRIPT` line if R is unavailable.
- User-level configuration is best for personal paths and private environment variables.

### 4.2 Project-level Registration

```powershell
cd R:\project\Mendelian_randomization
claude mcp add --scope project --transport stdio causal-mcp `
  -- "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe" -m mr_analysis_mcp.server
```

Project-level configuration creates or updates `.mcp.json`. It is suitable for sharing how the server is launched, but not for storing private credentials. Collaborators must explicitly trust the project MCP configuration in Claude Code.

### 4.3 `.mcp.json` Template

```json
{
  "mcpServers": {
    "causal-mcp": {
      "type": "stdio",
      "command": "R:\\project\\Mendelian_randomization\\mr_platform\\.venv\\Scripts\\python.exe",
      "args": ["-m", "mr_analysis_mcp.server"],
      "cwd": "R:\\project\\Mendelian_randomization\\mr_platform",
      "env": {
        "OPENGWAS_JWT_FILE": "R:\\project\\Mendelian_randomization\\openGWAS_Token.txt"
      }
    }
  }
}
```

Before committing a project-level `.mcp.json`, remove personal environment values or replace them with placeholders.

### 4.4 Claude Code Verification

```powershell
claude mcp list
claude mcp get causal-mcp
claude
```

Inside Claude Code:

```text
/mcp
```

Smoke-test prompt:

```text
List the tools exposed by causal-mcp. Then use search_gwas to search for body mass index and coronary heart disease GWAS datasets.
```

Successful registration should expose tools such as `search_gwas`, `fetch_gwas`, `select_instruments`, `run_mr`, `sensitivity_analysis`, `run_colocalization`, `interpret_results` and `generate_report`.

## 5. OpenAI Codex

Codex supports MCP in the CLI and IDE surfaces. Use user-level `~/.codex/config.toml` for private paths and environment variables. Project-level `.codex/config.toml` is loaded only for trusted projects and should remain secret-free.

### 5.1 Add from the CLI

```powershell
codex mcp add causal-mcp `
  --env OPENGWAS_JWT_FILE=R:\project\Mendelian_randomization\openGWAS_Token.txt `
  -- "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe" -m mr_analysis_mcp.server
```

With an Rscript path:

```powershell
codex mcp add causal-mcp `
  --env OPENGWAS_JWT_FILE=R:\project\Mendelian_randomization\openGWAS_Token.txt `
  --env CAUSALMCP_RSCRIPT=D:\ProgramData\R-4.6.0\bin\Rscript.exe `
  -- "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe" -m mr_analysis_mcp.server
```

### 5.2 `~/.codex/config.toml`

```toml
[mcp_servers.causal-mcp]
command = "R:\\project\\Mendelian_randomization\\mr_platform\\.venv\\Scripts\\python.exe"
args = ["-m", "mr_analysis_mcp.server"]
cwd = "R:\\project\\Mendelian_randomization\\mr_platform"
startup_timeout_sec = 30
tool_timeout_sec = 120
enabled = true

[mcp_servers.causal-mcp.env]
OPENGWAS_JWT_FILE = "R:\\project\\Mendelian_randomization\\openGWAS_Token.txt"
CAUSALMCP_RSCRIPT = "D:\\ProgramData\\R-4.6.0\\bin\\Rscript.exe"
```

Modify only the local paths if your checkout differs. Keep `args = ["-m", "mr_analysis_mcp.server"]`.

### 5.3 Project-level Codex Configuration

Optional project template:

```text
R:\project\Mendelian_randomization\.codex\config.toml
```

```toml
[mcp_servers.causal-mcp]
command = "R:\\project\\Mendelian_randomization\\mr_platform\\.venv\\Scripts\\python.exe"
args = ["-m", "mr_analysis_mcp.server"]
cwd = "R:\\project\\Mendelian_randomization\\mr_platform"
startup_timeout_sec = 30
tool_timeout_sec = 120
enabled = true
```

Do not store real tokens in project-level Codex configuration.

### 5.4 Codex Verification

Start Codex and run:

```text
/mcp
```

Smoke-test prompt:

```text
Use causal-mcp to show the available tool list. Then search for BMI and coronary heart disease GWAS datasets and summarize sample size, trait, source and MR suitability.
```

If Codex cannot find the server, check whether the project is trusted, whether the Python path exists, and whether Windows paths are correctly escaped in TOML.

## 6. Gemini CLI

Gemini CLI uses `mcpServers` in `settings.json` and also supports `gemini mcp add`.

### 6.1 Add from the CLI

```powershell
gemini mcp add -s user -t stdio `
  -e OPENGWAS_JWT_FILE=R:\project\Mendelian_randomization\openGWAS_Token.txt `
  causal-mcp `
  "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe" `
  -m mr_analysis_mcp.server
```

For a project-scoped entry:

```powershell
cd R:\project\Mendelian_randomization
gemini mcp add -s project -t stdio causal-mcp `
  "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe" `
  -m mr_analysis_mcp.server
```

### 6.2 `~/.gemini/settings.json`

```json
{
  "mcpServers": {
    "causal-mcp": {
      "command": "R:\\project\\Mendelian_randomization\\mr_platform\\.venv\\Scripts\\python.exe",
      "args": ["-m", "mr_analysis_mcp.server"],
      "cwd": "R:\\project\\Mendelian_randomization\\mr_platform",
      "env": {
        "OPENGWAS_JWT_FILE": "R:\\project\\Mendelian_randomization\\openGWAS_Token.txt"
      },
      "timeout": 600000,
      "trust": false
    }
  }
}
```

Long-running pQTL, colocalisation or batch MR tasks may need a higher timeout. Enable trust only when the repository and server command are trusted.

### 6.3 Gemini CLI Verification

```powershell
gemini mcp list
```

Prompt:

```text
Check whether causal-mcp is available, then call search_gwas for LDL cholesterol and coronary artery disease.
```

## 7. Gemini Code Assist / VS Code

Gemini Code Assist Agent Mode can read the Gemini MCP configuration. Edit the user configuration:

```text
~/.gemini/settings.json
```

On Windows this is usually:

```text
C:\Users\<username>\.gemini\settings.json
```

Use the same JSON configuration as Gemini CLI, save the file, reload the VS Code window and test:

```text
Use causal-mcp to list available Mendelian randomization tools and propose a reproducible BMI to CHD two-sample MR workflow.
```

## 8. Generic MCP Client Configuration

Many MCP clients accept a similar JSON structure:

```json
{
  "mcpServers": {
    "causal-mcp": {
      "command": "R:\\project\\Mendelian_randomization\\mr_platform\\.venv\\Scripts\\python.exe",
      "args": ["-m", "mr_analysis_mcp.server"],
      "cwd": "R:\\project\\Mendelian_randomization\\mr_platform",
      "env": {
        "OPENGWAS_JWT_FILE": "R:\\project\\Mendelian_randomization\\openGWAS_Token.txt"
      }
    }
  }
}
```

If a client requires a console executable rather than `python -m`, use:

```json
{
  "mcpServers": {
    "causal-mcp": {
      "command": "R:\\project\\Mendelian_randomization\\mr_platform\\.venv\\Scripts\\mr-analysis-mcp.exe",
      "args": [],
      "cwd": "R:\\project\\Mendelian_randomization\\mr_platform"
    }
  }
}
```

For collaboration and troubleshooting, `python -m mr_analysis_mcp.server` is easier to audit.

## 9. Post-installation Tests

### 9.1 Tool Visibility

```text
List all tools exposed by causal-mcp and group them into data search, data retrieval, instrument selection, MR analysis, sensitivity analysis, advanced analysis and reporting.
```

Expected tools include:

```text
search_gwas
fetch_gwas
harmonise_data
select_instruments
run_mr
sensitivity_analysis
run_colocalization
search_qtl
fetch_qtl
run_qtl_mr
interpret_results
generate_report
```

### 9.2 OpenGWAS Search

```text
Use causal-mcp search_gwas to search for body mass index, LDL cholesterol and coronary artery disease. Summarize candidate GWAS datasets suitable for two-sample MR.
```

Success criteria:

- real or built-in GWAS records are returned;
- trait, sample size, data source and identifier are shown;
- an invalid OpenGWAS token produces an explicit authentication error rather than a silent fallback.

### 9.3 End-to-end MR

```text
Use causal-mcp to run a minimal reproducible BMI to CHD two-sample MR:
1. Search and select exposure/outcome GWAS datasets.
2. Retrieve data.
3. Select instruments.
4. Harmonise alleles.
5. Run IVW, MR-Egger and weighted median.
6. Run heterogeneity, pleiotropy and leave-one-out sensitivity analyses.
7. Produce a concise methods and results summary.
```

This test covers data access, instrument handling, MR estimation, sensitivity analysis and report generation.

## 10. Troubleshooting

### 10.1 The Client Shows No Tools

Common causes:

- the client was not restarted after configuration changes;
- project-level MCP configuration has not been trusted;
- the `command` path does not exist;
- the virtual environment does not contain the package;
- Windows paths are not escaped correctly in JSON or TOML.

Checks:

```powershell
Test-Path "R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe"
cd R:\project\Mendelian_randomization\mr_platform
.\.venv\Scripts\python.exe -c "import mr_analysis_mcp; print('ok')"
```

### 10.2 The Server Starts with No Visible Output

This is normal for a stdio MCP server. It communicates with the client through standard input and output. Do not wrap the command in a script that prints logs to stdout, because extra output can corrupt the MCP protocol stream.

### 10.3 `ModuleNotFoundError: mr_analysis_mcp`

The client is using the wrong Python environment. Reinstall in the intended virtual environment:

```powershell
cd R:\project\Mendelian_randomization\mr_platform
.\.venv\Scripts\Activate.ps1
pip install -e .
```

Then ensure the client points to:

```text
R:\project\Mendelian_randomization\mr_platform\.venv\Scripts\python.exe
```

### 10.4 OpenGWAS Authentication Fails

Check that the token file exists:

```powershell
Test-Path R:\project\Mendelian_randomization\openGWAS_Token.txt
```

Check that the MCP client passes:

```text
OPENGWAS_JWT_FILE=R:\project\Mendelian_randomization\openGWAS_Token.txt
```

Never paste token text into a chat window or shared configuration file.

### 10.5 pQTL or Synapse Data Are Unavailable

Synapse, UKB-PPP and deCODE data may require controlled access, login approval or manual download. Installing the MCP client does not make these data available. Prepare local files according to `docs/PQTL_DATA_ACCESS.md` before running pQTL analyses.

### 10.6 Long Tasks Timeout

Large pQTL, colocalisation or batch MR jobs may exceed client defaults. Increase:

- Codex: `tool_timeout_sec`;
- Gemini: `timeout`;
- Claude Code: use the current CLI's MCP timeout controls or split the workflow into smaller tasks.

For manuscript work, first run a small smoke test and then run the full experiment.

### 10.7 Rscript Is Unavailable

If coloc or MR-PRESSO fails through the R bridge, check:

```powershell
Test-Path D:\ProgramData\R-4.6.0\bin\Rscript.exe
```

Without R, remove `CAUSALMCP_RSCRIPT` and run the pure-Python MR workflow first.

## 11. Minimal Collaborator Setup

Send collaborators the following minimal installation block:

```powershell
git clone <repo-url>
cd Mendelian_randomization\mr_platform
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -e .
```

Then register the MCP server in their preferred client:

```text
name: causal-mcp
command: <repo>\mr_platform\.venv\Scripts\python.exe
args: -m mr_analysis_mcp.server
cwd: <repo>\mr_platform
```

For real OpenGWAS data, create a local token file and pass:

```text
OPENGWAS_JWT_FILE=<repo>\openGWAS_Token.txt
```

## 12. Repository Templates

Secret-free configuration templates are provided in:

- `docs/mcp_client_configs/claude_code_project_mcp.example.json`
- `docs/mcp_client_configs/codex_config.example.toml`
- `docs/mcp_client_configs/gemini_settings.example.json`

Copy the relevant template to the client configuration location and adjust local paths. The templates contain no real tokens and are safe for documentation and release packaging.
