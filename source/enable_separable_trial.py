# Copyright (c) 2026 Timothy Charles Holborn
# CC BY-NC-ND 4.0 https://creativecommons.org/licenses/by-nc-nd/4.0/
from pathlib import Path
p=Path("sections.py")
s=p.read_text(encoding="utf-8")
s=s.replace('"balancedfit","affinefit"','"balancedfit","affinefit","separablefit"')
s=s.replace('mapped=kind.startswith("balancedfit")','mapped=kind.startswith(("balancedfit","separablefit"))')
s=s.replace('from balancedfit import mapped_refinement,longitudinal','import importlib\n        from balancedfit import mapped_refinement\n        map_fit=importlib.import_module("separablefit" if "separablefit" in kind else "balancedfit")\n        longitudinal=map_fit.longitudinal')
s=s.replace('"balancedfit3" in kind','"fit3" in kind').replace('"balancedfit2" in kind','"fit2" in kind')
s=s.replace("mapped_refinement(chart,resolution)","mapped_refinement(chart,resolution,transform=map_fit.landmark)").replace("mapped_refinement(chart,resolution,reverse=True)","mapped_refinement(chart,resolution,reverse=True,transform=map_fit.landmark)")
p.write_text(s,encoding="utf-8")
for name in ("flatfit_crossings.py","foramen_union.py"):
    p=Path(name)
    s=p.read_text(encoding="utf-8").replace(' or "balancedfit" in str(path):',' or "balancedfit" in str(path) or "separablefit" in str(path):')
    s=s.replace('or "balancedfit3" in str(path):','or "balancedfit3" in str(path) or "separablefit2" in str(path) or "separablefit3" in str(path):').replace('q=3 if "balancedfit3" in str(path)', 'q=3 if "fit3" in str(path)')
    s=s.replace('if "balancedfit" in str(path):\n            from balancedfit import longitudinal', 'if "balancedfit" in str(path) or "separablefit" in str(path):\n            longitudinal=importlib.import_module("separablefit" if "separablefit" in str(path) else "balancedfit").longitudinal')
    p.write_text(s,encoding="utf-8")
