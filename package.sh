#!/usr/bin/env bash
# Builds Phloem and puts it, with the programs it uses, in an archive in dist. For Linux and macOS;
# package.ps1 is for Windows.
#
#   bash package.sh [PROGRAMS]
#
# PROGRAMS is a folder made by programs/source/build.sh. Without it, the programs are built first.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
version=$(sed -n 's/^version = "\(.*\)"/\1/p' Cargo.toml | head -1)
mkdir -p dist
case $(uname -s)-$(uname -m) in
    Linux-x86_64) system=linux-x64 ;;
    Linux-aarch64) system=linux-arm64 ;;
    Darwin-arm64) system=macos-arm64 ;;
    Darwin-x86_64) system=macos-x64 ;;
    *) echo "This script is for Linux and macOS" >&2; exit 2 ;;
esac
# The libraries from Homebrew are for the version of macOS they were installed on.
case $system in macos-*) MACOSX_DEPLOYMENT_TARGET=$(sw_vers -productVersion | cut -d. -f1).0; export MACOSX_DEPLOYMENT_TARGET ;; esac
programs=${1:-dist/programs-$system}
[ -d "$programs" ] || bash programs/source/build.sh "$programs"
cargo build --release
binary=${CARGO_TARGET_DIR:-target}/release/phloem

name=Phloem-$version-$system
folder=dist/$name
rm -rf "$folder" "$folder.tar.gz" "$folder.zip"
mkdir -p "$folder/examples" "$folder/docs" "$folder/dictionaries"
cp README.md LICENSE "$folder/"
cp docs/GUIDE.md "$folder/docs/"
# Files to start from. Other files in examples may be someone's own data.
cp examples/demo_* examples/morphology_template.nex "$folder/examples/"
# The dictionaries are inside Phloem; their licenses must still come with it.
cp dictionaries/README.md dictionaries/en_US-COPYRIGHT.txt "$folder/dictionaries/"

case $system in
    linux-*)
        cp "$binary" "$folder/phloem"
        strip "$folder/phloem"
        cp -R "$programs" "$folder/programs"
        cp assets/logo/window-icon.png "$folder/phloem.png"
        tar czf "$folder.tar.gz" -C dist "$name"
        archive=$folder.tar.gz
        ;;
    macos-*)
        app=$folder/Phloem.app/Contents
        mkdir -p "$app/MacOS" "$app/Resources"
        cp "$binary" "$app/MacOS/phloem"
        cp -R "$programs" "$app/Resources/programs"
        icons=$(mktemp -d)/phloem.iconset
        mkdir "$icons"
        for size in 16 32 128 256; do
            sips -z $size $size assets/logo/icon-1024.png --out "$icons/icon_${size}x$size.png" > /dev/null
            sips -z $((size * 2)) $((size * 2)) assets/logo/icon-1024.png --out "$icons/icon_${size}x$size@2x.png" > /dev/null
        done
        iconutil -c icns "$icons" -o "$app/Resources/phloem.icns"
        cat > "$app/Info.plist" <<END
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
    <key>CFBundleName</key><string>Phloem</string>
    <key>CFBundleDisplayName</key><string>Phloem</string>
    <key>CFBundleIdentifier</key><string>io.github.chrisorgan.phloem</string>
    <key>CFBundleExecutable</key><string>phloem</string>
    <key>CFBundleIconFile</key><string>phloem</string>
    <key>CFBundlePackageType</key><string>APPL</string>
    <key>CFBundleShortVersionString</key><string>$version</string>
    <key>CFBundleVersion</key><string>$version</string>
    <key>LSMinimumSystemVersion</key><string>$MACOSX_DEPLOYMENT_TARGET</string>
    <key>NSHighResolutionCapable</key><true/>
    <key>NSHumanReadableCopyright</key><string>© 2026 Chris Organ. MIT license.</string>
</dict>
</plist>
END
        plutil -lint "$app/Info.plist"
        # Signed without a certificate: enough for Apple silicon to run it, not for Apple to know it.
        codesign --force --sign - "$folder/Phloem.app"
        codesign --verify --deep --strict "$folder/Phloem.app"
        ditto -c -k --keepParent "$folder" "$folder.zip"
        archive=$folder.zip
        ;;
esac
ls -l "$archive"
