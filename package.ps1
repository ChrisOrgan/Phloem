# Builds Phloem and puts it, with the programs it uses, in dist\Phloem and a zip file.
$ErrorActionPreference = 'Stop'
$root = $PSScriptRoot
# Without this, phloem.exe needs the Visual C++ runtime, which not every computer has.
$env:RUSTFLAGS = "-C target-feature=+crt-static"
cargo build --release --manifest-path (Join-Path $root 'Cargo.toml')
if ($LASTEXITCODE) { throw 'The build failed. If Phloem is open, close it and try again.' }
$version = (Select-String -Path (Join-Path $root 'Cargo.toml') -Pattern '^version = "(.+)"').Matches[0].Groups[1].Value
$dist = Join-Path $root 'dist'
$app = Join-Path $dist 'Phloem'
if (Test-Path $app) { Remove-Item $app -Recurse -Force }
New-Item -ItemType Directory -Force $app | Out-Null
Copy-Item (Join-Path $root 'target\release\phloem.exe'), (Join-Path $root 'README.md'), (Join-Path $root 'LICENSE') $app
Copy-Item (Join-Path $root 'programs') $app -Recurse
# Files to start from. Other files in examples may be someone's own data.
New-Item -ItemType Directory (Join-Path $app 'examples') | Out-Null
Copy-Item (Join-Path $root 'examples\demo_*'), (Join-Path $root 'examples\morphology_template.nex') (Join-Path $app 'examples')
New-Item -ItemType Directory (Join-Path $app 'docs') | Out-Null
Copy-Item (Join-Path $root 'docs\GUIDE.md') (Join-Path $app 'docs')
# The dictionaries are inside phloem.exe; their licenses must still come with it.
New-Item -ItemType Directory (Join-Path $app 'dictionaries') | Out-Null
Copy-Item (Join-Path $root 'dictionaries\README.md'), (Join-Path $root 'dictionaries\en_US-COPYRIGHT.txt') (Join-Path $app 'dictionaries')
$zip = Join-Path $dist "Phloem-$version-windows-x64.zip"
if (Test-Path $zip) { Remove-Item $zip }
Compress-Archive $app $zip
Get-Item $zip | Select-Object FullName, Length
