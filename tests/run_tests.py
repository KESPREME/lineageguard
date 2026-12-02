"""Fast direct runner for the unit tests (pytest works too but is slow here due to
per-test import overhead in this environment). Runs every test_* function and reports."""
import time, traceback
import test_disjointness as td
import test_submodularity as ts
import test_v6 as tv

def main():
    tests = [(m.__name__, getattr(mod, m.__name__))
             for mod in (td, ts, tv)
             for m in [getattr(mod, n) for n in dir(mod) if n.startswith("test_")]]
    ok = 0
    for name, fn in tests:
        t = time.time()
        try:
            fn(); print(f"PASS {name} ({time.time()-t:.1f}s)"); ok += 1
        except Exception:
            print(f"FAIL {name}"); traceback.print_exc()
    print(f"\n{ok}/{len(tests)} passed")
    return 0 if ok == len(tests) else 1

if __name__ == "__main__":
    import sys; sys.exit(main())
