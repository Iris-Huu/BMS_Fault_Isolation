# Run in an ordinary owner-controlled terminal when the managed app cannot write .git.
# This changes Git metadata only after local/remote content checks. No file cleanup.
$ErrorActionPreference = 'Stop'
Set-Location -LiteralPath (Split-Path -Parent $PSScriptRoot)
$taskPython = Join-Path (Get-Location) '.venv\Scripts\python.exe'
if (-not (Test-Path -LiteralPath $taskPython)) { $taskPython = 'python' }
& $taskPython -B tools/verify_repository.py
if ($LASTEXITCODE -ne 0) { throw 'Local byte verification failed; Git metadata was not changed.' }
$taskBranch = git branch --show-current
if ($taskBranch -ne 'main') { throw 'Expected main; inspect the current branch before syncing.' }
git diff --cached --quiet
if ($LASTEXITCODE -ne 0) { throw 'Staged changes exist; inspect them before syncing.' }
git fetch origin main --tags
if ($LASTEXITCODE -ne 0) { throw 'Fetch failed; Git branch/index were not reset.' }
$taskRemoteCommit = git rev-parse refs/remotes/origin/main
if ($LASTEXITCODE -ne 0) { throw 'Cannot resolve fetched main.' }
$taskRemoteLines = git show "${taskRemoteCommit}:results/repository_manifest.json"
if ($LASTEXITCODE -ne 0) { throw 'Fetched main has no cleanup manifest.' }
$taskRemoteManifest = [string]::Join("`n", $taskRemoteLines).Trim()
$taskLocalManifest = [System.IO.File]::ReadAllText((Join-Path (Get-Location) 'results/repository_manifest.json')).Trim()
if ($taskRemoteManifest -ne $taskLocalManifest) { throw 'Remote content changed; inspect it before syncing.' }
git reset --mixed $taskRemoteCommit
if ($LASTEXITCODE -ne 0) { throw 'Git metadata sync failed.' }
$taskStatus = git status --porcelain --untracked-files=normal
if ($taskStatus) { throw "Git metadata synced, but extra local changes remain:`n$taskStatus" }
Write-Output "Local main and GitHub match: $taskRemoteCommit"
