# PyInstaller build recipe: one double-clickable app with Python inside.
# Built automatically for macOS and Windows by .github/workflows/build-apps.yml
# Build by hand with:  pyinstaller sanger_screen_app.spec
import sys

block_cipher = None

a = Analysis(
    ['20261202_sanger_screen_web.py'],
    pathex=[],
    binaries=[],
    # the engine is imported from a file path, so it must ride along as data
    datas=[('20261202_sanger_screen.py', '.')],
    hiddenimports=['Bio', 'Bio.SeqIO', 'Bio.SeqIO.AbiIO', 'Bio.Align',
                   'Bio.Seq', 'Bio.SeqRecord'],
    hookspath=[],
    runtime_hooks=[],
    excludes=['tkinter', 'matplotlib', 'pytest'],
    cipher=block_cipher,
)
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz, a.scripts, [],
    exclude_binaries=True,
    name='SangerCloneScreen',
    debug=False,
    strip=False,
    upx=False,
    console=True,          # keep the log window: it shows progress and errors
)
coll = COLLECT(
    exe, a.binaries, a.zipfiles, a.datas,
    strip=False, upx=False, name='SangerCloneScreen',
)

if sys.platform == 'darwin':
    app = BUNDLE(
        coll,
        name='Sanger Clone Screen.app',
        bundle_identifier='be.kuleuven.cmvb.sangerclonescreen',
        info_plist={
            'CFBundleShortVersionString': '1.0.0',
            'NSHighResolutionCapable': True,
            'LSBackgroundOnly': False,
        },
    )
