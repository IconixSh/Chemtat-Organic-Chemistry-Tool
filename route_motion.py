"""Translate predictor trajectories into stages of the synthesis timeline."""
from rdkit import Chem

from chemistry import best_leaving_group, elimination_products, library_donor, model, products
from elimination_trajectory import EliminationTrajectory
from trajectory import Trajectory


def _dehydration(substrate, leaving, target):
    # Locate the beta carbon that produces this exact alkene before activating OH.
    alpha = substrate.GetAtomWithIdx(leaving).GetNeighbors()[0]
    for beta in alpha.GetNeighbors():
        if beta.GetAtomicNum() != 6 or not beta.GetTotalNumHs():
            continue
        product = Chem.RWMol(substrate)
        product.GetBondBetweenAtoms(alpha.GetIdx(), beta.GetIdx()).SetBondType(Chem.BondType.DOUBLE)
        product.RemoveAtom(leaving)
        Chem.SanitizeMol(product)
        if Chem.MolToSmiles(product) == target:
            product.SetIntProp("alpha", alpha.GetIdx())
            product.SetIntProp("beta", beta.GetIdx())
            oxygen = substrate.GetAtomWithIdx(leaving)
            oxygen.SetFormalCharge(1)
            oxygen.SetNumExplicitHs(2)
            Chem.SanitizeMol(substrate)
            return product
    raise ValueError("No matching dehydration site")


def _scene(track, substrate, donor, target, family, first=0, last=100):
    # Preserve spectator pi bonds and the beta C–H proton's identity throughout.
    orders = {}
    for fragment, offset in ((substrate, 0), (donor, track.offset)):
        for b in fragment.GetBonds():
            pair = tuple(sorted((offset+b.GetBeginAtomIdx(), offset+b.GetEndAtomIdx())))
            orders[pair] = b.GetBondTypeAsDouble()
    leaving = track.leaving
    departing = sorted(track.departing)
    incoming = list(range(track.offset, len(track.atoms)))
    kept = set(range(track.offset)) - set(departing)
    if family.startswith("E"):
        kept.remove(track.h)
    elif last==100:
        kept.update(incoming)
    frames = []
    for i in range(101):
        labels, xyz, bonds, partial, _, note, *pi = track.frame((first+(last-first)*i/100)/100)
        links = {tuple(sorted(pair)):orders.get(tuple(sorted(pair)),1) for pair in bonds}
        for a,b,n in partial:
            links[tuple(sorted((a,b)))] = round(n,4)
        for a,b,n in (pi[0] if pi else []):
            links[tuple(sorted((a,b)))] = 1+round(n,4)
        # Only the donor and departing site get partial charges while their
        # bonds change. A positively charged leaving group departs neutral.
        changing={idx for a,b,n in partial if .01<n<.99 for idx in (a,b)}
        donor_site=track.base if family.startswith("E") else track.donor
        initial=frames[0][2] if frames else labels
        signs={}
        if leaving in changing:
            signs[leaving]="δ+" if initial[leaving].endswith("+") else "δ−"
        if donor_site in changing:
            signs[donor_site]="δ−" if initial[donor_site].endswith("-") else "δ+"
        frames.append((xyz.round(3).tolist(), links, labels, note, signs))
    before, after = frames[0][1], frames[-1][1]
    changed = sorted(k for k in before.keys() | after.keys() if before.get(k)!=after.get(k))
    def edges(mapping):
        return [[a,b,n] for (a,b),n in mapping.items()]
    name = {"Br":"Bromide", "I":"Iodide", "Cl":"Chloride", "O":"Water"}.get(track.atoms[leaving],"Halide")
    return dict(symbols=track.atoms, start=frames[0][0], end=frames[-1][0],
                before=edges(before), after=edges(after), spatial=True, reagentAtoms=incoming,
                productStructure=target, productAtoms=sorted(kept),
                participants=[dict(structure=Chem.MolToSmiles(substrate),atoms=list(range(track.offset))),
                              dict(structure=Chem.MolToSmiles(donor),atoms=incoming)],
                annotations=[dict(atom=leaving,atoms=departing,kind="leaving",label=name+" · leaving group",
                                  detail="The leaving group takes the bonding pair as it departs.")],
                motion=[dict(xyz=xyz, orders={f"{a}-{b}":links.get((a,b),0) for a,b in changed},
                             labels=labels, note=note, partialCharges=signs) for xyz,links,labels,note,signs in frames])


def attach_motion(step, group):
    family = {"named-55":"SN1", "alkyl-ammonia":"SN2", "secondary-dehydration":"E1",
              "cyclohexanol-dehydration":"E1"}.get(group,step.get("mechanism"))
    if family not in ("SN1","SN2","E1","E2"):
        return
    step["mechanism"] = family
    substrate = Chem.MolFromSmiles(step.get("mechanismSubstrate",step["reactant"]))
    reagent = {"named-55":"O","alkyl-ammonia":"N"}.get(group,step.get("donor"))
    target = step["product"]
    try:
        donor,idx = library_donor(reagent or ("O" if family=="E1" else "[OH-]"))
        lg = best_leaving_group(substrate)
        if lg is None:
            raise ValueError("No leaving group")
        leaving = lg.GetIdx()
        # A planner edge can involve a different site than the default predictor.
        candidates = [a.GetIdx() for a in substrate.GetAtoms()
                      if a.GetSymbol() in ("Cl","Br","I","F") and a.GetDegree()==1
                      and a.GetNeighbors()[0].GetHybridization()==Chem.HybridizationType.SP3]
        if family.startswith("E"):
            if family=="E1" and lg.GetSymbol()=="O":
                alkene = _dehydration(substrate,leaving,target)
            else:
                leaving,alkene = next((i,m) for i in candidates
                                      for m in elimination_products(step["reactant"],leaving_index=i)
                                      if Chem.MolToSmiles(m)==target)
            track = EliminationTrajectory(substrate,donor,alkene,leaving,family,model,idx)
        else:
            if group in ("named-55","alkyl-ammonia"):
                target = step["stages"][-2]["model"]["productStructure"]
            # Reparse canonical donor SMILES with the reacting atom first.
            smiles = Chem.MolToSmiles(donor,rootedAtAtom=idx,canonical=False)
            donor = Chem.MolFromSmiles(smiles)
            source = step.get("mechanismSubstrate",step["reactant"])
            leaving,product = next((i,m) for i in candidates
                                   for m,_,_ in products(source,smiles,donor_index=0,leaving_index=i)
                                   if Chem.MolToSmiles(m)==target)
            track = Trajectory(substrate,donor,product,leaving,family,model)
        if group=="named-55":
            ion = step["stages"][0]["model"]["productStructure"]
            start = _scene(track,substrate,donor,ion,family,0,35)
            capture = _scene(track,substrate,donor,target,family,35,100)
            capture["participants"][0]=dict(structure=ion,atoms=start["productAtoms"])
            step["stages"][0]["model"]=start
            step["stages"][1]["model"]=capture
        else:
            scene = _scene(track,substrate,donor,target,family)
            if group=="alkyl-ammonia":
                scene["productLabel"]=step["stages"][0]["model"]["productLabel"]
                step["stages"][0]["model"]=scene
            else:
                step["animation"]=scene
    except (StopIteration, ValueError, RuntimeError, IndexError):
        # Never animate a different regioisomer when exact geometry is unavailable.
        step["motionWarning"]="Exact motion unavailable for this product. Showing mapped bond changes."
