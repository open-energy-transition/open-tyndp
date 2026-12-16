# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

# Alternative NSIS installer using pixi executable approach
# This installer bundles only the pixi executable and installs the environment on-demand

!include "MUI2.nsh"
!include "LogicLib.nsh"
!include "FileFunc.nsh"
!include "x64.nsh"
!include "nsDialogs.nsh"

# ------------------------------------------------------------------------------
# Installer Configuration
# ------------------------------------------------------------------------------

!define PRODUCT_NAME "Open-TYNDP"
# Version can be overridden via command line: makensis -DPRODUCT_VERSION=x.y.z
!ifndef PRODUCT_VERSION
  !define PRODUCT_VERSION "0.0.0-dev"
!endif
# Estimated size can be overridden via command line: makensis -DESTIMATED_SIZE=12345
!ifndef ESTIMATED_SIZE
  !define ESTIMATED_SIZE "50000"
!endif
# Release results archive, set by build_installer.sh
!ifndef RESULTS_URL
  !define RESULTS_URL "https://storage.googleapis.com/open-tyndp-data-store/outcomes/${PRODUCT_VERSION}/results-v${PRODUCT_VERSION}.zip"
!endif
!define PRODUCT_PUBLISHER "Open Energy Transition"
!define PRODUCT_WEB_SITE "https://github.com/open-energy-transition/open-tyndp"
!define PRODUCT_REPO_URL "https://github.com/open-energy-transition/open-tyndp.git"
!define PIXI_ENV_NAME "open-tyndp"
!define PRODUCT_UNINST_KEY "Software\Microsoft\Windows\CurrentVersion\Uninstall\${PRODUCT_NAME}"
!define PRODUCT_UNINST_ROOT_KEY "HKCU"

# Installer file name
Name "${PRODUCT_NAME} ${PRODUCT_VERSION}"
OutFile "..\open-tyndp-${PRODUCT_VERSION}-Windows-x86_64.exe"

# Default installation directory (user local appdata)
InstallDir "$LOCALAPPDATA\open-tyndp"

# Request user execution level (no admin required)
RequestExecutionLevel user

# Show details during installation
ShowInstDetails show
ShowUnInstDetails show

# Branding - replace "Nullsoft Install System" with OET
BrandingText "Open Energy Transition"

# Modern UI Configuration
!define MUI_ABORTWARNING
!define MUI_ICON "oet_logo.ico"
!define MUI_UNICON "oet_logo.ico"

# Branding - Open Energy Transition official colors
# Based on https://open-energy-transition.github.io/handbook/docs/Marketing/StyleGuide
!define MUI_WELCOMEFINISHPAGE_BITMAP "oet_logo.bmp"
!define MUI_HEADERIMAGE
!define MUI_HEADERIMAGE_BITMAP "${NSISDIR}\Contrib\Graphics\Header\nsis3-metro.bmp"
!define MUI_HEADERIMAGE_RIGHT

# Custom welcome page
!define MUI_WELCOMEPAGE_TITLE "Welcome to Open-TYNDP Setup"
!define MUI_WELCOMEPAGE_TITLE_3LINES
!define MUI_WELCOMEPAGE_TEXT "This wizard will guide you through the installation of Open-TYNDP, a workflow for building European energy system models.$\r$\n$\r$\nOpen-TYNDP is developed by Open Energy Transition - Accelerating the energy transition through open-source tools and data.$\r$\n$\r$\nIt sets up the Open-TYNDP app, which lets you explore results, change assumptions and start runs in your web browser. The app is a beta test version.$\r$\n$\r$\nClick Next to continue."

# Custom finish page
!define MUI_FINISHPAGE_TITLE "Installation Complete"
!define MUI_FINISHPAGE_TITLE_3LINES
!define MUI_FINISHPAGE_TEXT "Open-TYNDP has been installed successfully!$\r$\n$\r$\nStart it with the 'Open-TYNDP' shortcut on your desktop or in the Start Menu. It opens in your web browser; the first start can take a minute, or 5-15 minutes if the environment was not installed now. Keep the console window open while you use the app; stop it with 'Quit app' in the app's menu bar.$\r$\n$\r$\nThe app is a beta test version. For documentation and support, visit:"
!define MUI_FINISHPAGE_RUN
!define MUI_FINISHPAGE_RUN_TEXT "Start Open-TYNDP now"
!define MUI_FINISHPAGE_RUN_FUNCTION LaunchApp
!define MUI_FINISHPAGE_LINK "https://github.com/open-energy-transition/open-tyndp"
!define MUI_FINISHPAGE_LINK_LOCATION "https://github.com/open-energy-transition/open-tyndp"

# ------------------------------------------------------------------------------
# Macros
# ------------------------------------------------------------------------------

# Locate Windows binaries (cmd.exe, powershell.exe)
# Based on https://github.com/conda/constructor/blob/main/constructor/nsis/main.nsi.tmpl
!macro FindWindowsBinaries
    # Find cmd.exe and powershell.exe
    ReadEnvStr $R0 SystemRoot
    ReadEnvStr $R1 windir
    ${If} ${FileExists} "$R0"
        StrCpy $CMD_EXE "$R0\System32\cmd.exe"
        StrCpy $POWERSHELL_EXE "$R0\System32\WindowsPowerShell\v1.0\powershell.exe"
    ${ElseIf} ${FileExists} "$R1"
        StrCpy $CMD_EXE "$R1\System32\cmd.exe"
        StrCpy $POWERSHELL_EXE "$R1\System32\WindowsPowerShell\v1.0\powershell.exe"
    ${Else}
        # Cross our fingers binaries are in PATH
        StrCpy $CMD_EXE "cmd.exe"
        StrCpy $POWERSHELL_EXE "powershell.exe"
    ${EndIf}
!macroend

# ------------------------------------------------------------------------------
# Variables
# ------------------------------------------------------------------------------

Var /GLOBAL REPO_DIR
Var /GLOBAL INSTALL_ENV
Var /GLOBAL INCLUDE_RESULTS
Var /GLOBAL ENV_READY
Var /GLOBAL APP_ARGS
Var /GLOBAL PIXI_EXE
Var /GLOBAL CMD_EXE
Var /GLOBAL POWERSHELL_EXE

# Custom page variables
Var /GLOBAL Dialog
Var /GLOBAL Label
Var /GLOBAL DirRequest
Var /GLOBAL DirBrowse
Var /GLOBAL CheckBox
Var /GLOBAL ResultsCheckBox

# Uninstaller page variables
Var /GLOBAL UnDialog
Var /GLOBAL UnCheckBoxRepo
Var /GLOBAL UnCheckBoxPixiCache
Var /GLOBAL UnCheckBoxSnakemakeCache
Var /GLOBAL UnRemoveRepo
Var /GLOBAL UnRemovePixiCache
Var /GLOBAL UnRemoveSnakemakeCache

# ------------------------------------------------------------------------------
# Installer Pages
# ------------------------------------------------------------------------------

!insertmacro MUI_PAGE_WELCOME
!insertmacro MUI_PAGE_LICENSE "..\..\..\LICENSES\MIT.txt"

# Custom page for repository setup
Page custom RepositoryPageCreate RepositoryPageLeave

!insertmacro MUI_PAGE_INSTFILES
!insertmacro MUI_PAGE_FINISH

# Uninstaller pages
UninstPage custom un.UninstallOptionsPageCreate un.UninstallOptionsPageLeave
!insertmacro MUI_UNPAGE_INSTFILES

# Language
!insertmacro MUI_LANGUAGE "English"

# ------------------------------------------------------------------------------
# Functions for Custom Repository Page
# ------------------------------------------------------------------------------

Function RepositoryPageCreate
    !insertmacro MUI_HEADER_TEXT "Repository Setup" "Choose where to extract and install Open-TYNDP"

    nsDialogs::Create 1018
    Pop $Dialog

    ${If} $Dialog == error
        Abort
    ${EndIf}

    # Info text
    ${NSD_CreateLabel} 0 0 100% 24u "The Open-TYNDP repository contains the workflow scripts and configuration files.$\r$\n$\r$\nThis installer will extract the bundled git repository and use pixi to install the environment automatically.$\r$\n$\r$\nNote: Internet connection required for downloading packages from conda-forge."
    Pop $Label

    # Checkbox to enable/disable pixi install
    ${NSD_CreateCheckbox} 0 28u 100% 12u "Install environment automatically (recommended, requires internet)"
    Pop $CheckBox
    ${NSD_SetState} $CheckBox $INSTALL_ENV

    # Checkbox to add the release results
    ${NSD_CreateCheckbox} 0 42u 100% 12u "Include release results (recommended, downloads several GB)"
    Pop $ResultsCheckBox
    ${NSD_SetState} $ResultsCheckBox $INCLUDE_RESULTS

    # Directory label
    ${NSD_CreateLabel} 0 60u 100% 12u "Repository directory:"
    Pop $Label

    # Directory text field
    ${NSD_CreateDirRequest} 0 74u 85% 12u "$REPO_DIR"
    Pop $DirRequest

    # Browse button
    ${NSD_CreateBrowseButton} 86% 74u 14% 12u "Browse..."
    Pop $DirBrowse
    ${NSD_OnClick} $DirBrowse RepositoryBrowseClick

    # Installation location info
    ${NSD_CreateLabel} 0 94u 100% 48u "The pixi executable will be installed to %LOCALAPPDATA%\open-tyndp\pixi.exe.$\r$\n$\r$\nIf you choose to install the environment now, it will download ~500-800 MB and take 5-15 minutes. Otherwise, it will be installed on-demand when you first start Open-TYNDP, and the release results are not added. Files found next to this installer (offline variant) are used instead of downloads."
    Pop $Label

    nsDialogs::Show
FunctionEnd

Function RepositoryBrowseClick
    Pop $0
    nsDialogs::SelectFolderDialog "Select Repository Directory" "$PROFILE"
    Pop $0
    ${If} $0 != error
        ${NSD_SetText} $DirRequest "$0\open-tyndp-${PRODUCT_VERSION}"
    ${EndIf}
FunctionEnd

Function RepositoryPageLeave
    # Get the checkbox state for pixi install
    ${NSD_GetState} $CheckBox $INSTALL_ENV
    ${NSD_GetState} $ResultsCheckBox $INCLUDE_RESULTS

    # Get the directory
    ${NSD_GetText} $DirRequest $REPO_DIR

    # Check for spaces in path (causes issues with Snakemake)
    Push $REPO_DIR
    Call CheckForSpaces
    Pop $0
    ${If} $0 > 0
        MessageBox MB_OK|MB_ICONEXCLAMATION \
            "The repository path contains spaces, which will cause problems with Snakemake.$\n$\nPlease choose a path without spaces.$\n$\nCurrent path: $REPO_DIR"
        Abort
    ${EndIf}

    # An existing repository is only reused if it is at this release
    ${If} ${FileExists} "$REPO_DIR\.git"
        Call RepoIsThisRelease
        Pop $0
        ${If} $0 == 1
            MessageBox MB_YESNO|MB_ICONQUESTION \
                "Open-TYNDP ${PRODUCT_VERSION} already exists at:$\n$REPO_DIR$\n$\nUse the existing repository?" \
                IDYES skip_extract
            Abort
        ${EndIf}
        MessageBox MB_OK|MB_ICONEXCLAMATION \
            "The folder $REPO_DIR holds another version of Open-TYNDP.$\n$\nPlease choose another folder, for example $REPO_DIR-${PRODUCT_VERSION}."
        Abort
    ${EndIf}

    ${If} ${FileExists} "$REPO_DIR\*.*"
        MessageBox MB_YESNO|MB_ICONQUESTION \
            "The directory already exists and is not empty:$\n$REPO_DIR$\n$\nDo you want to continue anyway?" \
            /SD IDNO \
            IDYES continue_anyway
        Abort
        continue_anyway:
    ${EndIf}

    skip_extract:
FunctionEnd

# ------------------------------------------------------------------------------
# Installer Section
# ------------------------------------------------------------------------------

Section "Install" SecInstall
    SetOutPath "$INSTDIR"

    # Locate Windows binaries
    !insertmacro FindWindowsBinaries

    DetailPrint "Installing ${PRODUCT_NAME} ${PRODUCT_VERSION}..."

    # Create the installation directory if it doesn't exist
    CreateDirectory "$INSTDIR"

    # Copy the pixi executable
    # NOTE: You need to download pixi.exe for Windows first
    DetailPrint "Installing pixi executable..."
    File "pixi.exe"
    File "oet_logo.ico"

    # Set pixi path
    StrCpy $PIXI_EXE "$INSTDIR\pixi.exe"

    # Verify pixi works
    DetailPrint "Verifying pixi installation..."
    nsExec::ExecToLog '"$CMD_EXE" /D /C "$\"$PIXI_EXE$\" --version"'
    Pop $0
    ${If} $0 != 0
        MessageBox MB_OK|MB_ICONEXCLAMATION "Failed to verify pixi executable. Error code: $0"
        Abort "Installation failed"
    ${EndIf}

    # Extract the bundled repository, or reuse an existing one at this release
    ${If} ${FileExists} "$REPO_DIR\.git"
        Call RepoIsThisRelease
        Pop $0
        ${If} $0 != 1
            DetailPrint "The folder $REPO_DIR holds another version of Open-TYNDP. Choose another folder."
            Abort "Installation failed"
        ${EndIf}
        DetailPrint "Using the existing Open-TYNDP ${PRODUCT_VERSION} repository at $REPO_DIR"
    ${Else}
        DetailPrint "Extracting bundled repository to $REPO_DIR..."

        # Create repository directory
        CreateDirectory "$REPO_DIR"

        # Extract all bundled repository files
        SetOutPath "$REPO_DIR"
        File /r "..\repo-bundle\*.*"

        DetailPrint "Repository extracted successfully!"
    ${EndIf}

    # Store in registry for later use by the uninstaller
    WriteRegStr HKCU "Software\${PRODUCT_NAME}" "RepositoryPath" "$REPO_DIR"

    # Unpack the environment of the offline variant or install it if requested
    StrCpy $ENV_READY 0
    ${If} ${FileExists} "$REPO_DIR\.pixi\envs\${PIXI_ENV_NAME}"
        DetailPrint "Environment already installed, skipping..."
        StrCpy $ENV_READY 1
    ${ElseIf} ${FileExists} "$EXEDIR\open-tyndp-env.tar"
        DetailPrint "Using the environment pack next to the installer: $EXEDIR\open-tyndp-env.tar"
        nsExec::ExecToLog '"$EXEDIR\pixi-unpack.exe" "$EXEDIR\open-tyndp-env.tar" --output-directory "$REPO_DIR\.pixi\envs" --env-name ${PIXI_ENV_NAME}'
        Pop $0
        ${If} $0 != 0
            MessageBox MB_OK|MB_ICONEXCLAMATION "Failed to unpack the environment (error code: $0). Make sure pixi-unpack.exe is next to the installer."
            Abort "Installation failed"
        ${EndIf}
        Delete "$REPO_DIR\.pixi\envs\activate.*"
        nsExec::ExecToLog '"$REPO_DIR\.pixi\envs\${PIXI_ENV_NAME}\python.exe" -I "$REPO_DIR\utils\installers\adopt_unpacked_env.py" "$REPO_DIR\pixi.lock"'
        Pop $0
        ${If} $0 != 0
            MessageBox MB_OK|MB_ICONEXCLAMATION "Failed to register the unpacked environment with pixi (error code: $0)."
            Abort "Installation failed"
        ${EndIf}
        StrCpy $ENV_READY 1
    ${ElseIf} $INSTALL_ENV == ${BST_CHECKED}
        # Install the environment using pixi
        DetailPrint "Downloading the environment from conda-forge (no environment pack next to the installer)..."
        DetailPrint "This will download ~500-800 MB of packages..."
        DetailPrint "This may take 5-15 minutes depending on your internet connection..."

        # Change to repository directory and run pixi install
        # Use -v for info-level logging to show download/install progress
        SetOutPath "$REPO_DIR"
        nsExec::ExecToLog '"$CMD_EXE" /D /C "$\"$PIXI_EXE$\" install -e ${PIXI_ENV_NAME} -v"'
        Pop $0
        ${If} $0 != 0
            MessageBox MB_YESNO|MB_ICONEXCLAMATION \
                "Failed to install environment (error code: $0).$\n$\nDo you want to continue installation anyway?" \
                /SD IDYES \
                IDYES continue_without_env
            Abort "Installation cancelled"
            continue_without_env:
            DetailPrint "Environment installation failed, but continuing..."
        ${Else}
            DetailPrint "Environment installed successfully!"
            StrCpy $ENV_READY 1
        ${EndIf}
    ${Else}
        DetailPrint "Environment installation skipped. It will be installed on-demand when you first start Open-TYNDP."
    ${EndIf}

    # Add the release results: from the offline variant or the release's fixed URL
    ${If} $INCLUDE_RESULTS == ${BST_CHECKED}
    ${AndIf} $ENV_READY != 1
        DetailPrint "The release results were not added because the environment is not installed."
        DetailPrint "To add them later, run in 'Open-TYNDP terminal (advanced)':"
        DetailPrint "open-tyndp-app-get-results ${RESULTS_URL} --open-tyndp-root ."
    ${ElseIf} $INCLUDE_RESULTS == ${BST_CHECKED}
        StrCpy $R0 "${RESULTS_URL}"
        ${If} ${FileExists} "$EXEDIR\results-v${PRODUCT_VERSION}.zip"
            StrCpy $R0 "$EXEDIR\results-v${PRODUCT_VERSION}.zip"
            DetailPrint "Using the release results next to the installer: $R0"
        ${Else}
            DetailPrint "Downloading the release results from $R0..."
        ${EndIf}
        nsExec::ExecToLog '"$PIXI_EXE" run --manifest-path "$REPO_DIR\pixi.toml" -e ${PIXI_ENV_NAME} open-tyndp-app-get-results "$R0" --open-tyndp-root "$REPO_DIR"'
        Pop $0
        ${If} $0 != 0
            DetailPrint "The release results could not be added, see the details above. Open-TYNDP works without them."
            DetailPrint "To add them later, run in 'Open-TYNDP terminal (advanced)':"
            DetailPrint "open-tyndp-app-get-results ${RESULTS_URL} --open-tyndp-root ."
        ${EndIf}
    ${EndIf}

    # Create Start Menu and desktop shortcuts directly (no .bat files needed)
    DetailPrint "Creating shortcuts..."
    CreateDirectory "$SMPROGRAMS\${PRODUCT_NAME}"

    # App shortcut - starts the app in a console window and opens it in the browser
    # Closing the console stops the app, as does "Quit app" in the app; on errors the window stays open
    StrCpy $APP_ARGS '/c ""$PIXI_EXE" run --manifest-path "$REPO_DIR\pixi.toml" -e ${PIXI_ENV_NAME} open-tyndp-app --open-tyndp-root "$REPO_DIR" --pixi "$PIXI_EXE" --open-browser || pause"'
    SetOutPath "$REPO_DIR"
    CreateShortCut "$SMPROGRAMS\${PRODUCT_NAME}\Open-TYNDP.lnk" \
        "$CMD_EXE" "$APP_ARGS" "$INSTDIR\oet_logo.ico" 0 SW_SHOWNORMAL "" \
        "Explore results, change assumptions and start runs in your browser"
    CreateShortCut "$DESKTOP\Open-TYNDP.lnk" \
        "$CMD_EXE" "$APP_ARGS" "$INSTDIR\oet_logo.ico" 0 SW_SHOWNORMAL "" \
        "Explore results, change assumptions and start runs in your browser"

    # Terminal shortcut - launches PowerShell and executes pixi shell inside it
    # Adds INSTDIR to PATH so pixi command is available
    CreateShortCut "$SMPROGRAMS\${PRODUCT_NAME}\Open-TYNDP terminal (advanced).lnk" \
        "$POWERSHELL_EXE" \
        "-ExecutionPolicy ByPass -Command $\"$$env:PATH = '$INSTDIR;' + $$env:PATH; Set-Location '$REPO_DIR'; & '$INSTDIR\pixi.exe' shell -e ${PIXI_ENV_NAME}$\"" \
        "$POWERSHELL_EXE" \
        0 \
        SW_SHOWNORMAL \
        "" \
        "Launch PowerShell with Open-TYNDP environment"

    # Uninstaller shortcut
    CreateShortCut "$SMPROGRAMS\${PRODUCT_NAME}\Uninstall Open-TYNDP.lnk" \
        "$INSTDIR\Uninstall.exe" \
        "" \
        "$INSTDIR\Uninstall.exe" \
        0 \
        SW_SHOWNORMAL \
        "" \
        "Uninstall Open-TYNDP"

    # Write the uninstaller
    DetailPrint "Creating uninstaller..."
    WriteUninstaller "$INSTDIR\Uninstall.exe"

    # Write registry keys for Add/Remove Programs
    WriteRegStr ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "DisplayName" "${PRODUCT_NAME}"
    WriteRegStr ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "DisplayVersion" "${PRODUCT_VERSION}"
    WriteRegStr ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "Publisher" "${PRODUCT_PUBLISHER}"
    WriteRegStr ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "URLInfoAbout" "${PRODUCT_WEB_SITE}"
    WriteRegStr ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "UninstallString" "$INSTDIR\Uninstall.exe"
    WriteRegStr ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "InstallLocation" "$INSTDIR"
    WriteRegDWORD ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "NoModify" 1
    WriteRegDWORD ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "NoRepair" 1

    # Write estimated size (calculated at build time, in KB)
    WriteRegDWORD ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "EstimatedSize" ${ESTIMATED_SIZE}

    DetailPrint "Installation completed successfully!"

SectionEnd

# ------------------------------------------------------------------------------
# Uninstaller Page Functions
# ------------------------------------------------------------------------------

Function un.UninstallOptionsPageCreate
    !insertmacro MUI_HEADER_TEXT "Uninstall Options" "Choose what to remove"

    nsDialogs::Create 1018
    Pop $UnDialog

    ${If} $UnDialog == error
        Abort
    ${EndIf}

    # Info text
    ${NSD_CreateLabel} 0 0 100% 24u "Select which components you want to remove:$\r$\n$\r$\nWARNING: Removing the repository will delete all your work and configuration files!"
    Pop $Label

    # Read repository path from registry
    ReadRegStr $REPO_DIR HKCU "Software\${PRODUCT_NAME}" "RepositoryPath"

    # Repository checkbox
    ${NSD_CreateCheckbox} 0 30u 100% 12u "Remove repository directory and all work files"
    Pop $UnCheckBoxRepo
    ${If} $REPO_DIR != ""
    ${AndIf} ${FileExists} "$REPO_DIR"
        ${NSD_SetState} $UnCheckBoxRepo ${BST_UNCHECKED}
    ${Else}
        EnableWindow $UnCheckBoxRepo 0
    ${EndIf}

    # Repository path label
    ${If} $REPO_DIR != ""
    ${AndIf} ${FileExists} "$REPO_DIR"
        ${NSD_CreateLabel} 20u 44u 95% 12u "Location: $REPO_DIR"
        Pop $Label
    ${EndIf}

    # Pixi cache checkbox
    ${NSD_CreateCheckbox} 0 62u 100% 12u "Remove pixi/rattler cache directory"
    Pop $UnCheckBoxPixiCache
    ${NSD_SetState} $UnCheckBoxPixiCache ${BST_UNCHECKED}

    # Pixi cache path label
    ${NSD_CreateLabel} 20u 76u 95% 12u "Location: %LOCALAPPDATA%\rattler\cache"
    Pop $Label

    # Snakemake cache checkbox
    ${NSD_CreateCheckbox} 0 94u 100% 12u "Remove snakemake-pypsa-eur cache directory"
    Pop $UnCheckBoxSnakemakeCache
    ${NSD_SetState} $UnCheckBoxSnakemakeCache ${BST_UNCHECKED}

    # Snakemake cache path label
    ${NSD_CreateLabel} 20u 108u 95% 12u "Location: %LOCALAPPDATA%\snakemake-pypsa-eur"
    Pop $Label

    nsDialogs::Show
FunctionEnd

Function un.UninstallOptionsPageLeave
    # Get checkbox states
    ${NSD_GetState} $UnCheckBoxRepo $UnRemoveRepo
    ${NSD_GetState} $UnCheckBoxPixiCache $UnRemovePixiCache
    ${NSD_GetState} $UnCheckBoxSnakemakeCache $UnRemoveSnakemakeCache
FunctionEnd

# ------------------------------------------------------------------------------
# Uninstaller Section
# ------------------------------------------------------------------------------

Section "Uninstall"
    # Locate Windows binaries
    !insertmacro FindWindowsBinaries

    DetailPrint "Removing ${PRODUCT_NAME}..."

    # Remove repository if requested
    ${If} $UnRemoveRepo == ${BST_CHECKED}
        ReadRegStr $REPO_DIR HKCU "Software\${PRODUCT_NAME}" "RepositoryPath"
        ${If} $REPO_DIR != ""
            # Remove .pixi environment directory first
            Push "$REPO_DIR\.pixi"
            Push "pixi environment directory"
            Call un.RemoveDirectory

            # Remove repository directory
            Push "$REPO_DIR"
            Push "repository directory"
            Call un.RemoveDirectory
        ${EndIf}
    ${EndIf}

    # Remove pixi cache if requested
    ${If} $UnRemovePixiCache == ${BST_CHECKED}
        Push "$LOCALAPPDATA\rattler\cache"
        Push "pixi/rattler cache"
        Call un.RemoveDirectory
    ${EndIf}

    # Remove snakemake cache if requested
    ${If} $UnRemoveSnakemakeCache == ${BST_CHECKED}
        Push "$LOCALAPPDATA\snakemake-pypsa-eur"
        Push "snakemake-pypsa-eur cache"
        Call un.RemoveDirectory
    ${EndIf}

    # Remove Start Menu shortcuts
    DetailPrint "Removing Start Menu shortcuts..."
    Delete "$SMPROGRAMS\${PRODUCT_NAME}\Open-TYNDP.lnk"
    Delete "$SMPROGRAMS\${PRODUCT_NAME}\Open-TYNDP terminal (advanced).lnk"
    Delete "$DESKTOP\Open-TYNDP.lnk"
    Delete "$SMPROGRAMS\${PRODUCT_NAME}\Uninstall Open-TYNDP.lnk"
    RMDir "$SMPROGRAMS\${PRODUCT_NAME}"

    # Remove installation directory
    DetailPrint "Removing installation files..."
    Delete "$INSTDIR\pixi.exe"
    Delete "$INSTDIR\oet_logo.ico"
    Delete "$INSTDIR\Uninstall.exe"

    # Remove any remaining files and the installation directory
    RMDir "$INSTDIR"

    # Remove registry keys
    DeleteRegKey ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}"
    DeleteRegKey HKCU "Software\${PRODUCT_NAME}"

    DetailPrint "Uninstallation completed!"

SectionEnd

# ------------------------------------------------------------------------------
# Functions
# ------------------------------------------------------------------------------

# Check for spaces in a directory path
# http://nsis.sourceforge.net/Check_for_spaces_in_a_directory_path
Function CheckForSpaces
    Exch $R0
    Push $R1
    Push $R2
    Push $R3
    StrCpy $R1 -1
    StrCpy $R3 $R0
    StrCpy $R0 0
    loop:
        StrCpy $R2 $R3 1 $R1
        IntOp $R1 $R1 - 1
        StrCmp $R2 "" done
        StrCmp $R2 " " 0 loop
        IntOp $R0 $R0 + 1
    Goto loop
    done:
    Pop $R3
    Pop $R2
    Pop $R1
    Exch $R0
FunctionEnd

# Function to remove a directory quickly using cmd RMDIR followed by NSIS RMDir
# Parameters:
#   $0 - Directory path to remove
#   $1 - Description of what's being removed
Function un.RemoveDirectory
    Pop $1  # Description
    Pop $0  # Directory path

    ${If} ${FileExists} "$0"
        DetailPrint "Removing $1: $0"
        # Use cmd RMDIR first (faster for large directories)
        nsExec::Exec '"$CMD_EXE" /D /C RMDIR /Q /S "$0"'
        # Follow up with NSIS RMDir to ensure complete removal
        RMDir /r "$0"
    ${Else}
        DetailPrint "$1 not found at: $0"
    ${EndIf}
FunctionEnd

# Push 1 if the repository at $REPO_DIR is at this release (its pixi.toml has this version), else 0
Function RepoIsThisRelease
    StrCpy $2 'version = "v${PRODUCT_VERSION}"'
    StrLen $3 $2
    StrCpy $4 0
    ClearErrors
    FileOpen $0 "$REPO_DIR\pixi.toml" r
    ${IfNot} ${Errors}
        ${Do}
            FileRead $0 $1
            ${If} ${Errors}
                ${ExitDo}
            ${EndIf}
            StrCpy $1 $1 $3
            ${If} $1 == $2
                StrCpy $4 1
                ${ExitDo}
            ${EndIf}
        ${Loop}
        FileClose $0
    ${EndIf}
    ClearErrors
    Push $4
FunctionEnd

Function LaunchApp
    ExecShell "" "$SMPROGRAMS\${PRODUCT_NAME}\Open-TYNDP.lnk"
FunctionEnd

Function .onInit
    # Default repository directory, one per release; outside the profile if its path has spaces
    StrCpy $REPO_DIR "$PROFILE\open-tyndp-${PRODUCT_VERSION}"
    Push $REPO_DIR
    Call CheckForSpaces
    Pop $0
    ${If} $0 > 0
        ReadEnvStr $1 SystemDrive
        StrCpy $REPO_DIR "$1\open-tyndp-${PRODUCT_VERSION}"
    ${EndIf}
    StrCpy $INSTALL_ENV ${BST_CHECKED}
    StrCpy $INCLUDE_RESULTS ${BST_CHECKED}

    # Command line options for silent installs: /S [/REPO=<dir>] [/NOENV] [/NORESULTS] [/D=<pixi dir>]
    ${GetParameters} $R0
    ClearErrors
    ${GetOptions} $R0 "/REPO=" $R1
    ${IfNot} ${Errors}
        StrCpy $REPO_DIR $R1
    ${EndIf}
    ClearErrors
    ${GetOptions} $R0 "/NOENV" $R1
    ${IfNot} ${Errors}
        StrCpy $INSTALL_ENV ${BST_UNCHECKED}
    ${EndIf}
    ClearErrors
    ${GetOptions} $R0 "/NORESULTS" $R1
    ${IfNot} ${Errors}
        StrCpy $INCLUDE_RESULTS ${BST_UNCHECKED}
    ${EndIf}

    # Check if already installed
    ReadRegStr $R0 ${PRODUCT_UNINST_ROOT_KEY} "${PRODUCT_UNINST_KEY}" "UninstallString"
    ${If} $R0 != ""
        MessageBox MB_YESNO|MB_ICONQUESTION \
            "${PRODUCT_NAME} is already installed.$\n$\nDo you want to uninstall the existing version first?" \
            /SD IDYES \
            IDYES uninst
        Abort

        uninst:
            # Run the uninstaller, silently if this installer is silent
            ${If} ${Silent}
                ExecWait '"$R0" /S _?=$INSTDIR' $0
            ${Else}
                ExecWait '"$R0" _?=$INSTDIR' $0
            ${EndIf}
            # Check return code: 0 = success, non-zero = failure/cancelled
            ${If} $0 != 0
                MessageBox MB_OK|MB_ICONEXCLAMATION "Uninstallation failed or was cancelled (exit code: $0). Please uninstall manually before installing again."
                Abort
            ${EndIf}
    ${EndIf}
FunctionEnd
