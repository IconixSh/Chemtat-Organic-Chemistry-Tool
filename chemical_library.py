"""Shared chemical identities, planner conditions and chemical search."""
import json
import re
import sys
from html import unescape
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from chemistry import library_donor

ROOT = Path(__file__).parent
ENTRIES = json.loads((ROOT / "library_entries.json").read_text(encoding="utf8"))
RULES = {g["id"]: g["reagent"] for g in json.loads((ROOT / "route_rules.json").read_text(encoding="utf8"))}
CHEBI = "https://www.ebi.ac.uk/chebi/backend/api/public/"
PUB = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"


def fetch(url, body=None):
    request = Request(url, data=json.dumps(body).encode() if body is not None else None,
                      headers={"Accept":"application/json", "Content-Type":"application/json",
                               "User-Agent":"ReactionPathwayPredictor/1.0"})
    with urlopen(request, timeout=7) as response:
        return json.load(response)


def plain_label(value):
    # ChEBI marks up stereodescriptors for display. Keep the text for search
    # and rendering without treating external data as executable HTML.
    return re.sub(r"</?(?:em|i|b|strong|sub|sup|small|span)\b[^>]*>", "", unescape(value), flags=re.I).strip()


def record(name, smiles, source, url=None, roles=(), rules=(), element=None):
    if source in ("ChEBI", "PubChem"):
        name = plain_label(name)
        roles = [plain_label(role) for role in roles]
    return dict(name=name, smiles=smiles, roles=list(roles), rules=list(rules),
                sources=[dict(name=source, url=url)], element=element)


def identity(item):
    if item["element"]:
        return "atom:"+item["element"]
    mol=Chem.MolFromSmiles(item["smiles"]) if item["smiles"] else None
    return Chem.MolToSmiles(mol) if mol else item["name"].casefold()


def local(query, mode):
    query=query.casefold()
    rows=[]
    for name,smiles,aliases,roles,rules in ENTRIES:
        words=roles if mode=="role" else [name,*aliases,*[RULES[key] for key in rules]]
        if any(query in word.casefold() for word in words):
            rows.append(record(name,smiles,"Planner library",roles=roles,rules=rules))
    if mode=="name" and query:
        table=Chem.GetPeriodicTable()
        for n in range(1,119):
            symbol,name=table.GetElementSymbol(n),table.GetElementName(n)
            if query==symbol.casefold() or query in name.casefold():
                rows.append(record(name+" atom","["+symbol+"]","Periodic table",element=symbol))
    return rows


def chebi(query,mode):
    hits=fetch(CHEBI+"es_search/?"+urlencode({"term":query,"size":12}))["results"]
    if mode=="name":
        return [record(h["_source"]["name"],h["_source"]["smiles"],"ChEBI",
                       "https://www.ebi.ac.uk/chebi/"+h["_source"]["chebi_accession"])
                for h in hits[:12] if h["_source"].get("smiles")]
    role=next((h for h in hits if not h["_source"].get("smiles")
               and query.casefold() in plain_label(h["_source"]["name"]).casefold()),None)
    if not role:
        return []
    term=fetch(CHEBI+"compound/"+role["_id"]+"/")
    members=[r for r in term["ontology_relations"]["incoming_relations"] if r["relation_type"]=="has role"]
    def member(relation):
        compound=fetch(CHEBI+"compound/"+str(relation["init_id"])+"/")
        return record(compound["name"],(compound.get("default_structure") or {}).get("smiles"),"ChEBI",
                      "https://www.ebi.ac.uk/chebi/"+compound["chebi_accession"],[term["name"]])
    with ThreadPoolExecutor(max_workers=4) as pool:
        return list(pool.map(member,members[:8]))


def pubchem(query):
    try:
        data=fetch(PUB+"name/"+quote(query,safe="")+"/property/Title,SMILES/JSON")
    except HTTPError as exc:
        if exc.code==404:
            return []
        raise
    return [record(p["Title"],p.get("SMILES") or p.get("ConnectivitySMILES"),"PubChem",
                   "https://pubchem.ncbi.nlm.nih.gov/compound/"+str(p["CID"]))
            for p in data["PropertyTable"]["Properties"][:10]]


def search(query,mode,online=True):
    rows=local(query,mode)
    warnings=[]
    if query and online:
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs={"ChEBI":pool.submit(chebi,query,mode)}
            if mode=="name":
                jobs["PubChem"]=pool.submit(pubchem,query)
            for source,job in jobs.items():
                try:
                    rows.extend(job.result())
                except (OSError,ValueError,KeyError,TypeError):
                    warnings.append(source+" is unavailable. Its results may be missing.")
    supported={identity(r):r for r in local("","name")}
    combined={}
    for r in rows:
        key=identity(r)
        if key in supported:
            r["rules"]=supported[key]["rules"]
        if key not in combined:
            combined[key]=r
        else:
            previous=combined[key]
            previous["sources"].extend(s for s in r["sources"] if s not in previous["sources"])
            previous["roles"]=list(dict.fromkeys(previous["roles"]+r["roles"]))
    # An exact name belongs above matches on a longer condition or synonym.
    ranked=sorted(combined.values(),key=lambda r:r["name"].casefold()!=query.casefold())
    for row in ranked:
        try:
            library_donor(row["smiles"])
            row["donor"]=not row["element"]
        except ValueError:
            row["donor"]=False
    return dict(results=ranked,warnings=warnings)


if __name__=="__main__":
    try:
        data=json.load(sys.stdin)
        result=search(data["query"],data["mode"])
    except (OSError,KeyError,TypeError,ValueError) as exc:
        result={"error":str(exc)}
    print(json.dumps(result))
