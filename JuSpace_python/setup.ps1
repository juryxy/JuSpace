$ErrorActionPreference = 'Stop'
if (Get-Command py -ErrorAction SilentlyContinue) {
    & py -3 "$PSScriptRoot\scripts\setup.py" @args
} else {
    & python "$PSScriptRoot\scripts\setup.py" @args
}
exit $LASTEXITCODE
