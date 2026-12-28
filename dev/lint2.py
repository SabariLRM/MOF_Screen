"""Unused imports, unused local names and undefined names in the project's own code."""
import ast, builtins, sys
from pathlib import Path
R = Path("/Users/user45/Documents/mof-hmf")
for p in sorted([*R.glob("src/hmfscreen/*.py"), *R.glob("bin/*.py"), *R.glob("tests/*.py")]):
    t = ast.parse(p.read_text()); imp = {}
    for n in ast.walk(t):
        if isinstance(n, (ast.Import, ast.ImportFrom)) and not (isinstance(n, ast.ImportFrom) and n.module == "__future__"):
            for a in n.names: imp[(a.asname or a.name).split(".")[0]] = n.lineno
    used = {n.id for n in ast.walk(t) if isinstance(n, ast.Name) and isinstance(n.ctx, ast.Load)}; made = {n.id for n in ast.walk(t) if isinstance(n, ast.Name) and isinstance(n.ctx, (ast.Store, ast.Del))} | {n.name for n in ast.walk(t) if isinstance(n, (ast.FunctionDef, ast.ClassDef))} | {a.arg for n in ast.walk(t) if isinstance(n, (ast.FunctionDef, ast.Lambda)) for a in [*n.args.args, *n.args.kwonlyargs, *n.args.posonlyargs, *filter(None, [n.args.vararg, n.args.kwarg])]} | {n.name for n in ast.walk(t) if isinstance(n, ast.ExceptHandler) and n.name}
    un = sorted(k for k in imp if k not in used); miss = sorted(u for u in used if u not in made and u not in imp and not hasattr(builtins, u) and u not in ("__file__",))
    dead = sorted(m for m in made if m not in used and m not in ("_", "main", "run") and not m.startswith("test_") and any(isinstance(n, ast.Name) and n.id == m and isinstance(n.ctx, ast.Store) for f in ast.walk(t) if isinstance(f, ast.FunctionDef) for n in ast.walk(f)))
    if un or miss or dead: print(p.relative_to(R), "| unused imports", un, "| undefined", miss, "| set but unused in a function", dead)
