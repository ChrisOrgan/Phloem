; The Windows installer, made by package.ps1 with Inno Setup 6 from the files in dist\Phloem.
; package.ps1 gives Version and Arch (x64 or arm64).
#ifndef Version
  #error Run package.ps1, which makes the installer
#endif

[Setup]
AppId=ChrisOrgan.Phloem
AppName=Phloem
AppVersion={#Version}
AppVerName=Phloem {#Version}
AppPublisher=Chris Organ
AppPublisherURL=https://github.com/ChrisOrgan/Phloem
VersionInfoVersion={#Version}
; For this user only, so no administrator password is needed, and PRANK can write beside itself.
PrivilegesRequired=lowest
DefaultDirName={autopf}\Phloem
DisableProgramGroupPage=yes
LicenseFile=LICENSE
SetupIconFile=assets\logo\phloem.ico
UninstallDisplayIcon={app}\phloem.exe
WizardStyle=modern
OutputDir=dist
OutputBaseFilename=Phloem-{#Version}-windows-{#Arch}-setup
#if Arch == "arm64"
; The programs that come with Phloem are for x64, which only Windows 11 runs on ARM.
MinVersion=10.0.22000
ArchitecturesAllowed=arm64
ArchitecturesInstallIn64BitMode=arm64
#else
MinVersion=10.0
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
#endif

[Tasks]
Name: desktopicon; Description: "Create a &desktop shortcut"; Flags: unchecked

[Files]
Source: "dist\Phloem\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\Phloem"; Filename: "{app}\phloem.exe"
Name: "{autodesktop}\Phloem"; Filename: "{app}\phloem.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\phloem.exe"; Description: "Open Phloem"; Flags: nowait postinstall skipifsilent
