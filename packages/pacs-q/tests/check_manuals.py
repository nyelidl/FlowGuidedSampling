"""Validate the parallel structural, command, schema and link contracts."""
import json
from pathlib import Path
import re

import yaml

from pacsq import __version__
from pacsq.engines import ENGINES
from pacsq.selection import MODULES

root=Path(__file__).resolve().parents[1]
docs=root/"docs"
languages=("EN","JA","ZH","TH")
source=json.loads((docs/"manual_text.json").read_text())
manuals=[(docs/f"USER_MANUAL_{lang}.md").read_text(encoding="utf-8") for lang in languages]
code=lambda doc:re.findall(r'^```([a-z]+)\n(.*?)^```$',doc,re.M|re.S)
assert len(source["chapters"])==13
for n,doc in enumerate(manuals):
    assert doc.startswith(f"# PaCS-Q {__version__}")
    assert re.findall(r"^## (\d+)\.",doc,re.M)==list(map(str,range(1,14)))
    assert code(doc)==code(manuals[0])
    assert "�" not in doc
    for name in languages:
        assert f"(USER_MANUAL_{name}.md)" in doc
    for chapter in source["chapters"]:
        assert chapter["body"][n] in doc and chapter["title"][n] in doc
    for data in source["methods"].values():
        assert data["body"][n] in doc and data["title"][n] in doc
for path in [root/"README.md", *(docs/f"USER_MANUAL_{lang}.md" for lang in languages)]:
    for target in re.findall(r"\]\(([^ )]+)\)",path.read_text()):
        if not target.startswith(("https://","http://","#")):
            assert (path.parent/target.split("#")[0]).is_file(),(path,target)
for lang,text in code(manuals[0]):
    if lang!="yaml":
        continue
    cfg=yaml.safe_load(text)
    if "engine" in cfg:
        assert cfg["engine"]["type"] in ENGINES
        assert cfg["selection"]["type"] in MODULES
    else:
        assert all(x["type"] in MODULES for x in cfg["observables"].values())
assert any("\u0e00"<=c<="\u0e7f" for c in manuals[3])
assert any("\u3040"<=c<="\u30ff" for c in manuals[1])
assert any("\u4e00"<=c<="\u9fff" for c in manuals[2])
assert f"version: {__version__}" in (root/"CITATION.cff").read_text()
print(f"{len(manuals)} UTF-8 manuals, 13 chapters each, {len(code(manuals[0]))} identical code blocks")
print("Registered methods, citation version and relative links verified.")
