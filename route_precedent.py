"""Look up an exact conversion on demand without changing the selected route."""
import json
import sys
from rdkit import Chem
from route_planner import resolve
from patent_reactions import exact


def lookup(data):
    start=Chem.MolToSmiles(resolve(data["reactant"]))
    target=Chem.MolToSmiles(resolve(data["target"]))
    patent=exact(start,target)
    if patent:
        return dict(url=patent["url"],inputs=patent["inputs"]+patent["agents"],
                    message="An indexed USPTO patent reaction lists this reactant and product. Review the source row for participants and provenance.")
    return {"message":"No matching reaction in the local patent index."}


if __name__=="__main__":
    try: print(json.dumps(lookup(json.load(sys.stdin))))
    except (ValueError,KeyError,TypeError) as exc: print(json.dumps({"error":str(exc)}))
