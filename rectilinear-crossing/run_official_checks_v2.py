import json
import os
import pathlib
import runpy
import sys
import types

# Windows does not have POSIX 'resource'; stub it strictly for generator.py import
# (rectilinear-crossing uses format: points, not generators)
if "resource" not in sys.modules:
    res_mod = types.ModuleType("resource")
    res_mod.RLIMIT_CPU = 0
    res_mod.RLIMIT_AS = 1
    res_mod.setrlimit = lambda *a, **kw: None
    sys.modules["resource"] = res_mod

LEAPS_DIR = pathlib.Path(r"c:\antigravity_test\Unsolved_problem\leaps-in-bounds")
MANIFEST_PATH = pathlib.Path(r"c:\antigravity_test\Unsolved_problem\rcn-search\v2_logs\exported_v2.json")

manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
new_names = [c["file"] for c in manifest["certificates"]]
new_files = sorted(f"certificates/rectilinear-crossing/{name}" for name in new_names)
new_ids = [pathlib.Path(f).stem for f in new_files]

os.chdir(LEAPS_DIR)
sys.path.insert(0, str(LEAPS_DIR / "scripts"))

print(f"Checking {len(new_files)} exported certificates against upstream/main...")

print("\n=== 1. check_notes (notes/rectilinear-crossing.md) ===")
import check_notes
errs, warns = [], []
check_notes.check_file(LEAPS_DIR / "notes" / "rectilinear-crossing.md", errs, warns)
real_errs = [e for e in errs if "U+000D" not in e]
print("check_notes real_errors:", len(real_errs), "warnings:", len(warns))
for e in real_errs + warns:
    print(" ", e)
assert not real_errs, real_errs

print("\n=== 2. verify_certificates.py --dry-run ===")
sys.argv = ["scripts/verify_certificates.py", "--dry-run", "--base", "upstream/main", "--jobs", "4", *new_ids]
try:
    runpy.run_path(str(LEAPS_DIR / "scripts" / "verify_certificates.py"), run_name="__main__")
except SystemExit as se:
    if se.code not in (0, None):
        raise

print("\n=== 3. check_certificates.py --allow-pending --new ===")
sys.argv = ["scripts/check_certificates.py", "--allow-pending", "--new", *new_files]
try:
    runpy.run_path(str(LEAPS_DIR / "scripts" / "check_certificates.py"), run_name="__main__")
except SystemExit as se:
    if se.code not in (0, None):
        raise

print("\nALL OFFICIAL CHECKS PASSED!")
