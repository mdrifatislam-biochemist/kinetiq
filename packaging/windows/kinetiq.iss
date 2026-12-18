; Inno Setup script for kinetiq-<version>-windows-setup.exe.
; Build with:  python packaging/windows/build.py   (runs PyInstaller first, then this)
; Installs for the current user only, so no administrator password is needed
; (works on university and lab computers).

#ifndef AppVersion
  #define AppVersion "0.0.0"
#endif
#ifndef NumericVersion
  #define NumericVersion "0.0.0"
#endif

[Setup]
AppId={{8E3C2C1B-6F4A-4C1E-9B7D-5A2F0D9C4E61}
AppName=kinetiq
AppVersion={#AppVersion}
AppVerName=kinetiq {#AppVersion}
AppPublisher=Md Rifat Islam
AppPublisherURL=https://github.com/mdrifatislam-biochemist/kinetiq
AppSupportURL=https://github.com/mdrifatislam-biochemist/kinetiq/issues
AppUpdatesURL=https://github.com/mdrifatislam-biochemist/kinetiq/releases
DefaultDirName={autopf}\kinetiq
DisableProgramGroupPage=yes
PrivilegesRequired=lowest
PrivilegesRequiredOverridesAllowed=commandline dialog
LicenseFile=..\..\LICENSE
OutputDir=..\..\dist
OutputBaseFilename=kinetiq-{#AppVersion}-windows-setup
SetupIconFile=kinetiq.ico
UninstallDisplayIcon={app}\kinetiq.exe
UninstallDisplayName=kinetiq {#AppVersion}
Compression=lzma2/max
SolidCompression=yes
WizardStyle=modern
; kinetiq.exe holds this mutex while open: setup asks to close kinetiq before updating or uninstalling.
AppMutex=kinetiq-desktop-app
CloseApplications=yes
ArchitecturesAllowed=x64compatible
ArchitecturesInstallIn64BitMode=x64compatible
VersionInfoVersion={#NumericVersion}
VersionInfoDescription=kinetiq installer

[Tasks]
Name: "desktopicon"; Description: "{cm:CreateDesktopIcon}"; GroupDescription: "{cm:AdditionalIcons}"

[Files]
Source: "..\..\dist\kinetiq\*"; DestDir: "{app}"; Flags: ignoreversion recursesubdirs createallsubdirs

[Icons]
Name: "{autoprograms}\kinetiq"; Filename: "{app}\kinetiq.exe"; Comment: "Enzyme kinetics and dose-response fitting"
Name: "{autodesktop}\kinetiq"; Filename: "{app}\kinetiq.exe"; Tasks: desktopicon

[Run]
Filename: "{app}\kinetiq.exe"; Description: "Start kinetiq now"; Flags: nowait postinstall skipifsilent

[UninstallDelete]
; logs and the window's browser data
Type: filesandordirs; Name: "{localappdata}\kinetiq"
