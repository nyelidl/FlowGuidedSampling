"""Build parallel UTF-8 manuals from the English chapter outline and translations."""
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from pacsq import __version__
from pacsq.config import SYSTEM,SAMPLING,OUTPUT,ENGINES,MODULES
from pacsq.schema import REQUIRED
from pacsq.selection import SASA_RADII
from parmed.periodic_table import Element

LANGS=("EN","JA","ZH","TH")
NAV=dict(zip(LANGS,("English","日本語","简体中文","ภาษาไทย")))
navigation=" | ".join(f"[{name}](USER_MANUAL_{lang}.md)" for lang,name in NAV.items())
source=json.loads((ROOT/"docs/manual_text.json").read_text(encoding="utf-8"))
commands={
 3: """pacs_q_tool check examples/distance.yaml
pacs_q_md --config examples/distance.yaml
pacs_q_tool status --run-dir examples/results_distance
pacs_q_tool merge --run-dir examples/results_distance""",
 4: """pacs_q_tool list
pacs_q_tool info distance
pacs_q_tool init distance --engine openmm -o distance.yaml""",
 9: """pacs_q_tool status
pacs_q_tool merge
pacs_q_tool vmd""",
 10: """pacs_q_md --config examples/stripped.yaml
pacs_q_tool merge --run-dir examples/results_stripped --strip-water --strip-ions --removable-ion 'Na+'
pacs_q_tool vmd --run-dir examples/results_stripped""",
}
methods=("distance","rmsd","contact","rg","sasa","signed_distance","fm")
engine_examples = {"openmm": ("nve", "npt"), "amber": ("amber",), "qmmm": ("qmmm",)}

def block(lang,value):
    return f"```{lang}\n{value.rstrip()}\n```"

def example(name, run=True):
    file=ROOT/"examples"/f"{name}.yaml"
    main="pacs_q_fm" if name.startswith("fm") else "pacs_q" if name=="qmmm" else "pacs_q_md"
    label = f"[`examples/{name}.yaml`](../examples/{name}.yaml)"
    snippet = label + "\n\n" + block("yaml", file.read_text())
    if not run:
        return snippet
    return snippet + "\n\n" + block("bash", f"pacs_q_tool check examples/{name}.yaml\n{main} --config examples/{name}.yaml")

def table(fields,header):
    output=["| "+" | ".join(header)+" |","|---|---|---|---|---|"]
    for name,d in fields.items():
        tp=d.kind if isinstance(d.kind,tuple) else (d.kind,)
        default="*" if d.default is REQUIRED else json.dumps(d.default)
        limits=", ".join(str(x) for x in d.choices) if d.choices else (
            f"≥ {d.lower}" if d.lower is not None else "—")
        output.append(f"| `{name}` | `{' / '.join(i.__name__ for i in tp)}` | `{default}` | {d.unit or '—'} | {limits} |")
    return "\n".join(output)

for idx,language in enumerate(LANGS):
    T=lambda row:row[idx]
    prompt = lambda key: T(source["prompts"][key])
    content=[f"# PaCS-Q {__version__} · {T(source['manual'])}",navigation]
    for number,chapter in enumerate(source["chapters"],1):
        content.extend([f"## {number}. {T(chapter['title'])}",T(chapter["body"])])
        if number in commands:
            content.append(block("bash",commands[number]))
        if number == 2:
            content.extend((f"### {prompt('env')}",
                            block("bash", "python -m venv .venv\nsource .venv/bin/activate")))
            for label, install, command in (
                ("OpenMM", "'.[openmm]'", "pacs_q_md"),
                ("AMBER / QM/MM", ".", "pacs_q"),
                ("OpenMM + FM-Guidance", "'../fm-guidance[train]' '.[fm]'", "pacs_q_fm"),
            ):
                content.extend((f"### {label}",
                                block("bash", f"python -m pip install {install}\n{command} --version")))
        if number==4:
            content.extend((prompt("config_check"), block("bash", "pacs_q_tool check distance.yaml")))
            for name,fields in (("system",SYSTEM),("sampling",SAMPLING),("output",OUTPUT)):
                content.extend((f"### `{name}`",table(fields,T(source["headers"]))))
        if number==5:
            for name in methods:
                item=source["methods"][name]
                content.extend((f"### {T(item['title'])} · `{name}`",T(item["body"]),
                                table(MODULES[name].fields,T(source["headers"]))))
                content.append(prompt("fm_ref") if name == "fm" else example(name, run=name != "distance"))
                if name=="sasa":
                    content.extend((f"**{prompt('sasa')}** · "+", ".join(f"{Element[z]} {radius:.2f}" for z,radius in SASA_RADII.items()),))
                if name=="signed_distance":
                    content.extend((T(source["membrane"]),example("membrane")))
        if number==6:
            for eng in ENGINES:
                value = ENGINES[eng]
                content.extend((f"### `engine.type: {eng}`",table(value.fields,T(source["headers"]))))
                for name, fields in value.sections.items():
                    content.extend((f"#### `engine.{name}`",table(fields,T(source["headers"]))))
                for name in engine_examples.get(eng, ()):
                    content.append(example(name))
        if number==7:
            content.extend((f"### {prompt('fm_make')}",
                            block("bash", "pacs_q_tool init fm --engine openmm -o fm.yaml"),
                            T(source["fm_resources"]),
                            f"### {T(source['zero_title'])}",T(source["zero"]),
                            prompt("fm_edit"), example("fm", run=False),
                            block("bash", "pacs_q_tool prepare fm --config fm.yaml\npacs_q_fm --config fm.yaml"),
                            f"### {T(source['ft_title'])}",T(source["ft"]),example("fm_finetuned"),
                            f"### {T(source['observables_title'])}",T(source["observables"]),
                            block("yaml",'''observables:
  pocket_distance:
    type: distance
    group1: "resname LIG"
    group2: "resid 25 26"
  reference_rmsd:
    type: rmsd
    group: "resname LIG and not name H*"
    reference: reference.pdb
    alignment: "protein and name CA"
    reference_alignment: "protein and name CA"''')))
        if number==8:
            content.append(block("text",'''results/
  initial/state.npz
  initial/stored.pdb
  resolved_config.yaml
  run_metadata.json
  progress.dat
  cycles/000001/candidate_scores.csv
  cycles/000001/cycle.json
  cycles/000001/selected_segment.npz
  cycles/000001/selected_restart.npz
  fm_cache/
  analysis/'''))
            content.extend((f"**{prompt('resume_md')}**",
                            block("bash", "pacs_q_md --config examples/distance.yaml --resume"),
                            f"**{prompt('resume_fm')}**",
                            block("bash", "pacs_q_fm --config fm.yaml --resume")))
        if number == 9:
            content.extend((prompt("view"), block("tcl", "source v.vmd"),
                            prompt("clean"), block("bash", "pacs_q_tool clean --dry-run")))
        if number == 12:
            content.extend(("**1.x**", block("bash", "pacs_q_tool merge --run-dir old/MDrun --initial old/start.rst7"),
                            "**OpenMM**", block("bash", "pacs_q_md -cy 100 -cd 5 -e OpenMM -cf legacy.json -p system.prmtop -c system.rst7 -s 'resname LIG' -s2 'resid 25' -m b"),
                            "**YAML**", block("bash", "pacs_q_md --config distance.yaml --resume -cy 150")))
        if number == 13:
            content.extend(("- [PaCS-Q · J. Chem. Theory Comput.](https://doi.org/10.1021/acs.jctc.5c00169)\n"
                            "- [PaCS-Q · J. Chem. Inf. Model.](https://doi.org/10.1021/acs.jcim.5c00936)",
                            T(source["citations"])))
    (ROOT/"docs"/f"USER_MANUAL_{language}.md").write_text("\n\n".join(content)+"\n",encoding="utf-8")
