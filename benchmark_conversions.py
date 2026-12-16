"""Run with the project's RDKit Python. Each proposed method is independent of route search."""
import json
from time import perf_counter
from rdkit import Chem
from route_planner import plan

# Starting material, target, proposed conditions (space separates steps), optional partner
CASES = """CCBr CCO ethanolic-base acid-hydration
CCCl CCI iodide
CCBr CCOCC ethoxide
CCBr CCN alkyl-ammonia
CCBr CCC#N nitrile-extension
CCBr CCC(=O)O nitrile-extension nitrile-hydrolysis
CCBr CCOC(C)=O acetate-alkylation
CCBr CC(=O)O hydroxide dichromate-alcohol aldehyde-oxidation
CCBr C=C ethanolic-base
CC(Br)C CC=C ethanolic-base
CCC(Br)C CC=CC ethanolic-base
CC(C)(C)Br CC(C)(C)O named-55
CC(C)O CC=C secondary-dehydration
OC1CCCCC1 C1=CCCCC1 cyclohexanol-dehydration
C1=CCCCC1 O=C(O)CCCCC(=O)O oxidative-ozonolysis
C1=CCCCC1 C1CCCCC1 nickel-hydrogenation
C1=CCCCC1 OC1CCCCC1 acid-hydration
CC=C CC(C)O acid-hydration
CC=C CCCO hydroboration-oxidation
CC=C CCCBr radical-hbr
CC=C CC(C)Br hbr
CC=C CC(C)Cl hcl
C=C BrCCBr alkene-dibromination
C=C OCCO alkene-diol
C#C CC hydrogen
CCO CC=O dmp
CCO CC(=O)O dichromate-reflux
CC(C)O CC(C)=O dichromate-alcohol
CC(C)=O CC(C)O borohydride
CC=O CCO borohydride
CC=O CC(=O)O aldehyde-oxidation
CCO CCBr alcohol-bromination
CCO CCCl alcohol-chlorination
CCO CCC#N alcohol-bromination nitrile-extension
CC(=O)O CCO acid-reduction
CC(=O)O CC(=O)Cl acid-chloride
CC(=O)Cl CC(N)=O acyl-ammonia
CC(=O)Cl CC(=O)O acyl-water
CC(=O)O CCOC(C)=O esterification | CCO
CCOC(C)=O CCO hydrolysis
c1ccccc1 Brc1ccccc1 benzene-bromination
c1ccccc1 O=[N+]([O-])c1ccccc1 arene-nitration
c1ccccc1 Nc1ccccc1 arene-nitration nitro-reduction
Nc1ccccc1 Oc1ccccc1 diazotization diazo-oh
Brc1ccccc1 Oc1ccccc1 named-18
Brc1ccccc1 CC(O)c1ccccc1 component:Mg+component:(C₂H₅)₂O component:CH₃CHO component:H₂O
Brc1ccccc1 c1ccc(-c2ccccc2)cc1 suzuki | OB(O)c1ccccc1
Cc1ccccc1 O=C(O)c1ccccc1 sidechain-oxidation
CC(=O)CC C[C@H](O)CC borohydride
CC(C)Br CC(C)O ethanolic-base acid-hydration"""


def run(case):
    spec,_,partner=case.partition(" | ")
    start,target,*conditions=spec.split()
    query=dict(reactant=start,target=target,partner=partner)
    goal=Chem.CanonSmiles(target)
    report=dict(start=start,target=target,conditions=conditions,partner=partner)
    report.update(motion=[],fallbacks=[],methodSteps=[])
    def inspect(steps,kind):
        for s in steps:
            if not s.get("mechanism"):
                continue
            phases=s.get("stages") or [{"model":s["animation"]}]
            motions=[p["model"]["motion"] for p in phases if p["model"].get("motion")]
            if not motions or any(len(m)!=101 for m in motions):
                report["fallbacks"].append([kind,s["mechanism"],s["product"]])
            else:
                report["motion"].append(s["mechanism"])
    begin=perf_counter()
    try:
        result=plan(dict(query,mode="routes"))
        routes=[result["steps"],*result.get("alternatives",[])] if result["steps"] else []
        report["steps"]=[len(path) for path in routes]
        for path in routes:
            inspect(path,"planner")
        report["mechanisms"]=[s["mechanism"] for path in routes for s in path if s.get("mechanism")]
        report["planned"]=bool(routes) and all(path[-1]["product"]==goal and
            [s["reactant"] for s in path]==[Chem.CanonSmiles(start)]+[s["product"] for s in path[:-1]]
            for path in routes) and report["steps"]==sorted(report["steps"])
        report["shortest"]=[s["reagent"] for s in result["steps"]]
    except Exception as exc:
        report.update(planned=False,plannerError=str(exc))
    mid=perf_counter()
    try:
        method=dict(query,mode="check-method",groups=[s.split("+") for s in conditions],picks={})
        checked=plan(method)
        if checked["verdict"]=="choose":
            # Only choose explicit final products. Never guess a missing intermediate.
            i=checked["branchStep"]
            if i==len(conditions)-1:
                for n,step in enumerate(checked["outcomes"]):
                    if step["product"]==goal:
                        method["picks"][str(i)]=n
                        checked=plan(method)
                        break
        checked_steps=checked["stages"]+checked["outcomes"]
        inspect(checked_steps,"custom")
        report["methodSteps"]=[s["reagent"] for s in checked_steps]
        report["method"]=checked["verdict"]
        report["message"]=checked["message"]
    except Exception as exc:
        report.update(method="error",message=str(exc))
    report.update(planSeconds=round(mid-begin,3),checkSeconds=round(perf_counter()-mid,3))
    return report


if __name__=="__main__":
    for case in CASES.splitlines():
        print(json.dumps(run(case)),flush=True)
