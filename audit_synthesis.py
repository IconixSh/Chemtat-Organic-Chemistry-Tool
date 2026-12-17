"""Exercise each planner rule, including its substrate restrictions, without route ranking."""
from collections import Counter
import json
from rdkit import Chem, RDLogger
from route_planner import RULES, STANDALONE, possible, modeled_step

PROBES = """CCCBr CCCCl CCCO CCC=O CCC(=O)O CCC(N)=O CCC#N C=CCC CC(Cl)C CC(C)O
CC(=O)C C1=CCCCC1 C#CC CCOC(=O)CC CCOC(=O)C CCC(=O)Cl CCCN CC[Mg]Br
C=CCO OCc1ccccc1 O=[N+]([O-])c1ccccc1 Brc1ccccc1 CC(=O)[O-] CCO[Mg]Br
CC(=O)OC(C)=O CC=C C=C CCBr CCCl CCO CC=O C#C CC(=O)O CC#N CCO[Mg]Cl CC=C(C)C""".split()
PARTNERS = { "esterification":"CCO", "acyl-alcohol":"CCO", "acyl-amine":"CN",
             "suzuki":"OB(O)c1ccccc1", "carboxylate-alkylation":"CC(=O)[O-]" }


def probe(group, rule):
    key=group["id"]
    partner=Chem.MolFromSmiles(PARTNERS[key]) if key in PARTNERS else None
    for start in ([rule["probe"]] if "probe" in rule else [rule["substrate"]] if "substrate" in rule else PROBES):
        mol=Chem.MolFromSmiles(start)
        for goal,g,r,inputs,product in possible(mol,partner,{key},STANDALONE):
            if rule is r:
                return modeled_step(Chem.MolToSmiles(mol),goal,g,r,inputs,product,goal)


def validate(step):
    phases=step.get("stages") or [{"model":step["animation"]}]
    json.dumps(phases,allow_nan=False)
    for phase in phases:
        model=phase["model"]
        if "coproducts" not in model:
            continue
        assert model["spatial"], "2D fallback"
        assert sum(model["chargesBefore"].values())-model.get("electronChange",0)==sum(model["chargesAfter"].values())
        atoms=model["productAtoms"]+[i for m in model["coproducts"] for i in m["atoms"]]
        assert sorted(atoms)==list(range(len(model["symbols"])))
        for coords in [model["start"],*model["path"],model["end"]]:
            assert len(coords)==len(atoms) and all(len(p)==3 for p in coords)
    if "coproducts" in phases[-1]["model"]:
        assert phases[-1]["model"]["productStructure"]==step["product"]
    if step.get("stages"):
        final=phases[-1]["model"].get("productStructure")
        if final:
            assert step["product"] in final.split("."), (step["conditionId"],final,step["product"])


if __name__=="__main__":
    RDLogger.DisableLog("rdApp.*")
    counts=Counter()
    for group,rule,_ in RULES+STANDALONE:
        step=probe(group,rule)
        status=("unmatched" if not step else "staged" if len(step.get("stages",[]))>1 else
                "motion" if step["animation"].get("motion") else "single")
        if step:
            try:
                if "scope" in rule:
                    assert step.get("stages") or step["animation"].get("motion"), "Missing scaffold animation"
                validate(step)
            except (ValueError,AssertionError) as exc:
                print("failed",group["id"],exc)
                status="failed"
        counts[status]+=1
        print(status,group["id"],step["reactant"] if step else "-",step["product"] if step else "-")
    print(counts)
    if counts["failed"] or counts["unmatched"]:
        raise SystemExit(1)
