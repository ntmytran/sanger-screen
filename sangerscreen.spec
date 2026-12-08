# PyInstaller build spec - one file for Windows and Linux, a proper .app
# bundle (directory form, as macOS requires) for macOS.
# Build with:  pyinstaller sangerscreen.spec --noconfirm
import sys

MACOS = sys.platform == "darwin"
block_cipher = None

a = Analysis(
    ['20261207_sanger_screen_app.py'],
    pathex=[],
    binaries=[],
    # the engine and the page travel inside the bundle
    datas=[('20261202_sanger_screen.py', '.'),
           ('20261202_sanger_screen_web.py', '.')],
    hiddenimports=['Bio', 'Bio.Align', 'Bio.SeqIO', 'Bio.SeqIO.AbiIO',
                   'Bio.Seq', 'Bio.SeqRecord', 'flask', 'jinja2',
                   'werkzeug', 'tkinter'],
    hookspath=[],
    runtime_hooks=[],
    excludes=['matplotlib', 'pandas', 'scipy', 'PyQt5', 'PySide2',
              'notebook', 'IPython'],
    cipher=block_cipher,
    noarchive=False,
)
pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

if MACOS:
    # directory form: a .app is a folder, so EXE holds scripts only
    exe = EXE(pyz, a.scripts, [], exclude_binaries=True,
              name='SangerScreen', debug=False, strip=False, upx=False,
              console=False, target_arch=None, codesign_identity=None,
              entitlements_file=None)
    coll = COLLECT(exe, a.binaries, a.zipfiles, a.datas, strip=False,
                   upx=False, name='SangerScreen')
    app = BUNDLE(coll, name='SangerScreen.app', icon=None,
                 bundle_identifier='be.kuleuven.cmvb.sangerscreen',
                 info_plist={'NSHighResolutionCapable': True,
                             'LSBackgroundOnly': False,
                             'CFBundleShortVersionString': '1.0.0'})
else:
    exe = EXE(pyz, a.scripts, a.binaries, a.zipfiles, a.datas, [],
              name='SangerScreen', debug=False, strip=False, upx=False,
              runtime_tmpdir=None, console=False)
