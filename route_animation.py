"""Annotate atom-mapped route endpoints with identifiable participants and departures."""
from collections import Counter

import numpy as np


def leaving_groups(model, group):
    start,end,symbols=model["start"],model["end"],model["symbols"]
    missing={i for i,p in enumerate(start) if p is not None and end[i] is None}
    bonds=model["before"]
    neighbors=[set() for _ in symbols]
    for a,b,_ in bonds:
        neighbors[a].add(b)
        neighbors[b].add(a)
    annotations=[]
    while missing:
        fragment={missing.pop()}
        frontier=list(fragment)
        while frontier:
            found=neighbors[frontier.pop()] & missing
            fragment.update(found)
            missing.difference_update(found)
            frontier.extend(found)
        attachments=[(a,b) for a in fragment for b in neighbors[a]-fragment]
        if len(attachments)!=1: continue
        root,anchor=attachments[0]
        composition=Counter(symbols[i] for i in fragment)
        if composition=={"H":1}: continue
        name=None
        if composition=={"O":1,"H":2} and group in ("named-11a","named-11b"):name="Water"
        if group!="phenyl-grignard" and len(fragment)==1 and symbols[root] in ("Br","Cl","I","F") and symbols[anchor]=="C":
            name={"Br":"Bromide","Cl":"Chloride","I":"Iodide","F":"Fluoride"}[symbols[root]]
        elif composition=={"N":2} and any(n==3 and {a,b}==fragment for a,b,n in bonds):
            name="Nitrogen (N₂)"
        elif group.startswith("acyl-") and symbols[root]=="O" and composition["O"]==2:
            name="Carboxylate"
        elif group=="acylation" and composition=={"C":2,"H":3,"O":2}:
            name="Acetate"
        elif group=="chromate-cleavage" and symbols[root]=="Cr":
            name="Reduced chromium fragment"
        elif group=="iodine-cleavage" and symbols[root]=="I":
            name="Reduced iodine fragment"
        elif group=="oxidant-activation" and symbols[anchor]=="I" and symbols[root]=="O":
            name="Acetate"
        elif group=="hydrolysis" and symbols[root]=="O" and composition["C"]:
            name="Alkoxy group"
        elif composition=={"O":1,"H":1} and group in {
            "cyclohexanol-dehydration","secondary-dehydration","aldol-ketone-dehydration",
            "esterification","methyl-ester","n-formylation","chromate-ester"}:
            name="Water after protonation"
        if not name:
            annotations.append(dict(atom=root,atoms=sorted(fragment),label="Fragment absent from target",kind="fragment",
                detail="The target omits this fragment. Its final chemical form is unresolved."))
            continue
        # Translate the whole fragment away from its attached atom, preserving internal bonds.
        vector=np.array(start[root])-start[anchor]
        shift=np.array(end[anchor])-start[anchor]+2.8*vector/max(np.linalg.norm(vector),.001)
        for i in fragment:
            end[i]=(np.array(start[i])+shift).round(3).tolist()
        model["after"].extend([a,b,n] for a,b,n in bonds if a in fragment and b in fragment)
        if name in ("Bromide","Chloride","Iodide","Fluoride","Carboxylate","Acetate"):
            model.setdefault("chargesAfter",{})[root]=-1
        detail=f"{name} leaves as the {symbols[anchor]}–{symbols[root]} bond breaks."
        if name=="Water after protonation":
            # Add the acid-supplied proton at the water endpoint (H–O–H ~104.5°).
            h=next(i for i in fragment if symbols[i]=="H")
            axis=np.array(end[h])-end[root]
            axis/=np.linalg.norm(axis)
            normal=np.cross(axis,np.eye(3)[np.argmin(abs(axis))])
            normal/=np.linalg.norm(normal)
            location=np.array(end[root])+.96*(-.25*axis+.968*normal)
            model["after"].append([root,len(symbols),1])
            fragment.add(len(symbols))
            model.setdefault("textTargets",[]).append(dict(
                terms=["Acidification","H⁺","additional hydrogen","proton exchange","acidic medium"],
                atoms=[len(symbols)], caption="Hydrogen supplied by the acidic medium", endpoint="end"))
            symbols.append("H")
            start.append(None)
            end.append(location.round(3).tolist())
            detail="The oxygen is protonated and leaves as water. The additional hydrogen represents proton exchange with the acidic medium."
        if name=="Alkoxy group":
            detail="The acyl carbon–oxygen bond breaks. The departing alkoxide can accept a proton to form the alcohol."
        annotations.append(dict(atom=root,atoms=sorted(fragment),label=name+" · leaving group",kind="leaving",detail=detail,
                                endpoint="end" if name=="Water after protonation" else None))
    model["annotations"]=annotations


def describe_changes(model):
    """Describe actual atom pairs, including atoms supplied or removed outside the mapping."""
    before,after=({tuple(sorted((a,b))):n for a,b,n in model[k]} for k in ("before","after"))
    changes=[]
    for pair in sorted(before.keys()|after.keys()):
        old,new=before.get(pair,0),after.get(pair,0)
        if old==new:continue
        a,b=pair
        if all(model["end"][i] is None for i in pair) or all(model["start"][i] is None for i in pair):
            continue
        atoms="–".join(f"{model['symbols'][i]}{i+1}" for i in pair)
        action="forms" if not old else "breaks" if not new else f"changes from order {old:g} to {new:g}"
        changes.append(f"{atoms} {action}")
    model["bondChanges"]=changes
    model["participants"]=[dict(p) for p in model.get("participants",[])]
    assigned={i for p in model["participants"] for i in p["atoms"]}
    remaining=set(model.get("reagentAtoms",[]))-assigned
    # Explicit suppliers added by mechanism-specific stages may not be among the
    # original reaction inputs. Group their connected atoms for the scene key.
    while remaining:
        group={remaining.pop()}
        frontier=set(group)
        while frontier:
            neighbors={b if a in frontier else a for a,b,_ in model["before"] if a in frontier or b in frontier}
            frontier=neighbors & remaining
            remaining-=frontier
            group.update(frontier)
        if not any(model["start"][i] is not None for i in group):
            continue
        note=next((n["label"] for n in model.get("annotations",[]) if n["atom"] in group),None)
        counts=Counter(model["symbols"][i] for i in group)
        composition="".join(element+(str(n) if n>1 else "") for element,n in sorted(counts.items()))
        model["participants"].append(dict(label=note or f"Reagent atoms · {composition}",atoms=sorted(group)))
    for participant in model["participants"]:
        atoms=set(participant["atoms"])
        events=[]
        for pair in sorted(before.keys()|after.keys()):
            old,new=before.get(pair,0),after.get(pair,0)
            if old==new or not atoms.intersection(pair):
                continue
            a,b=pair
            # Report mapped exchanges only; a disappearing graph has no known destination.
            if any(model["start"][i] is None and model["end"][i] is None for i in pair):
                continue
            if all(model["end"][i] is None for i in pair) or all(model["start"][i] is None for i in pair):
                continue
            action="forms" if not old else "breaks" if not new else f"{old:g} → {new:g}"
            events.append(f"{model['symbols'][a]}{a+1}–{model['symbols'][b]}{b+1}: {action}")
        participant["changes"]=events


def added_reagent(model,group,geometry):
    """Match atoms gained at a specific product site to a known molecular donor."""
    new=[i for i,p in enumerate(model["start"]) if p is None]
    symbols=model["symbols"]
    def supplier(indices,smiles,label,center):
        elements,xyz,_,bonds=geometry(smiles)
        # Indices correspond to this donor's atom order, including explicit H.
        if [symbols[i] for i in indices]!=elements:
            return False
        origin=np.array(model["end"][center])
        tip=next(i for i in indices if model["end"][i] is not None)
        direction=np.array(model["end"][tip])-origin
        base=origin+3.5*direction/max(np.linalg.norm(direction),.001)
        for i,point in zip(indices,xyz-xyz[0]+base):
            model["start"][i]=point.round(3).tolist()
        model["before"].extend([indices[a],indices[b],n] for a,b,n in bonds)
        model["reagentAtoms"].extend(indices)
        model.setdefault("participants",[]).append(dict(label=label,structure=smiles,atoms=list(indices)))
        model["annotations"].append(dict(atom=indices[0],label=label,atoms=list(indices),kind="reagent"))
        return True
    gained={}
    for a,b,_ in model["after"]:
        if a in new and b not in new:gained[a]=b
        if b in new and a not in new:gained[b]=a
    if group=="amide-reduction" and len(new)==2 and all(symbols[i]=="H" and i in gained for i in new):
        # Map both hydrides to a single representative donor in this net view.
        base=len(symbols)
        symbols.extend(["Al","H","H"])
        model["start"].extend([None]*3)
        model["end"].extend([None]*3)
        supplier([base,*new,base+1,base+2],"[AlH4-]","Aluminium hydride donor",gained[new[0]])
        model["action"]="Two hydrogens from aluminium hydride replace the carbonyl oxygen. The C–N bond stays intact. This net view combines consecutive transfers and omits aluminium-containing waste and workup."
        return
    if group in ("hydrogen","nickel-hydrogenation") and len(new) in (2,4) and all(symbols[i]=="H" and i in gained for i in new):
        sites=sorted(set(gained.values()))
        if len(sites)!=2:return
        left,right=([i for i in new if gained[i]==site] for site in sites)
        for a,b in zip(left,right):
            supplier([a,b],"[H][H]","H from H₂",gained[a])
        model["action"]="The metal surface dissociates H₂. Follow the highlighted hydrogen atoms onto the two carbons as the carbon–carbon bond order falls. The view tracks net transfer; adsorption on the catalyst surface is omitted."
    elif group in ("hbr","hcl") and len(new)==2:
        halogen="Br" if group=="hbr" else "Cl"
        ordered=sorted(new,key=lambda i:symbols[i]=="H")
        if all(i in gained for i in ordered) and supplier(ordered,halogen,"H"+halogen+" donor",gained[ordered[0]]):
            x,h=ordered
            stages=transfer_stages(model,[x],[(x,h)],[
                ("Protonation","The alkene takes H from the hydrogen halide. The H–halogen bond breaks as the C–H bond forms, giving a carbocation."),
                ("Halide capture","The halide donates a lone pair to the positively charged carbon and forms the carbon–halogen bond.")])
            planar_intermediate(stages[0]["model"],stages[1]["model"],gained[x])
            intermediate_charges(stages[0],stages[1],{x:-1,gained[x]:1})
            stages[1]["model"]["annotations"]=[dict(atom=x,label=halogen+"⁻ · nucleophile",kind="reagent")]
            return stages
    elif group=="acid-hydration" and sorted(symbols[i] for i in new)==["H","H","O"]:
        oxygen=next(i for i in new if symbols[i]=="O")
        proton=next(i for i in new if symbols[i]=="H" and i in gained)
        oh=next(i for i in new if i not in (proton,oxygen))
        # The alkene receives an acid proton. A separate water supplies the alcohol oxygen.
        _,water_xyz,_,_=geometry("O")
        carbon=np.array(model["end"][gained[oxygen]])
        o_end=np.array(model["end"][oxygen])
        attack=o_end-carbon
        attack/=np.linalg.norm(attack)
        water_xyz=water_xyz-water_xyz[0]+o_end+2.8*attack
        extra=len(symbols)
        symbols.append("H")
        model["start"].append(None)
        model["end"].append(None)
        water=[oxygen,oh,extra]
        for i,point in zip(water,water_xyz):model["start"][i]=point.round(3).tolist()
        model["before"].extend([[oxygen,oh,1],[oxygen,extra,1]])
        model["reagentAtoms"].extend(water)
        acid_symbols,xyz,_,bonds=geometry("[OH3+]")
        h_end=np.array(model["end"][proton])
        axis=h_end-np.array(model["end"][gained[proton]])
        xyz=xyz-xyz[1]+h_end+3*axis
        acid=[]
        for k,(element,p) in enumerate(zip(acid_symbols,xyz)):
            if k==1:
                i=proton
                model["start"][i]=p.round(3).tolist()
            else:
                i=len(symbols)
                symbols.append(element)
                model["start"].append(p.round(3).tolist())
                model["end"].append(model["start"][i])
            acid.append(i)
        for a,b,n in bonds:
            edge=[acid[a],acid[b],n]
            model["before"].append(edge)
            model["after"].append([extra if i==proton else i for i in edge[:2]]+[n])
        model["reagentAtoms"].extend(acid)
        model["end"][extra]=model["start"][proton]
        model["participants"].extend([
            dict(label="Acid proton donor",structure="[OH3+]",terms=["H⁺","hydronium"],atoms=acid),
            dict(label="Attacking water",structure="O",atoms=water)])
        model["annotations"]=[dict(atom=acid[0],label="Acid / water",kind="reagent"),
                              dict(atom=oxygen,label="Attacking water",kind="reagent")]
        model["chargesBefore"]={acid[0]:1}
        model["chargesAfter"]={acid[0]:1}
        stages=transfer_stages(model,water,[],[
            ("Protonation","Hydronium donates a proton to the alkene. A carbocation develops on the more substituted carbon."),
            ("Water capture","A water oxygen donates a lone pair to the carbocation, forming the C–O bond of the protonated alcohol.")])
        capture,release=transfer_stages(stages[1]["model"],[extra],[],[
            ("Water capture",stages[1]["action"]),
            ("Deprotonation","Solvent water accepts a proton from the oxonium ion. The neutral alcohol forms and hydronium is regenerated.")])
        capture["model"]["end"][extra]=(o_end+water_xyz[2]-water_xyz[0]).round(3).tolist()
        # Carry the same oxygen-bound proton through the shared intermediate.
        release["model"]["start"][extra]=capture["model"]["end"][extra]
        planar_intermediate(stages[0]["model"],capture["model"],gained[oxygen])
        intermediate_charges(stages[0],capture,{gained[oxygen]:1})
        intermediate_charges(capture,release,{oxygen:1})
        return [stages[0],capture,release]
    elif group in ("borohydride","ethyl-grignard","carbonyl-addition","phenyl-addition","formaldehyde-addition") and all(symbols[i]=="H" and i in gained for i in new):
        by_element={symbols[gained[i]]:i for i in new}
        if "O" not in by_element:return
        # Show the active borohydride ion and a water molecule for aqueous workup.
        # Only the transferred H is retained from each donor in the target.
        def hydrogen_donor(smiles,h,label):
            elements,xyz,_,bonds=geometry(smiles)
            index=elements.index("H")
            center=np.array(model["end"][gained[h]])
            unit=np.array(model["end"][h])-center
            unit/=np.linalg.norm(unit)
            # Place the donor's heavy atom behind the transferred H.
            local=xyz-xyz[index]
            donor_axis=local[0]/np.linalg.norm(local[0])
            normal=donor_axis-unit
            if np.linalg.norm(normal)>.001:
                normal/=np.linalg.norm(normal)
                local-=2*np.outer(local@normal,normal)
            ids=[]
            for k,(element,point) in enumerate(zip(elements,center+3.4*unit+local)):
                if k==index:
                    i=h
                    model["start"][i]=point.round(3).tolist()
                else:
                    i=len(symbols)
                    symbols.append(element)
                    model["start"].append(point.round(3).tolist())
                    model["end"].append(None)
                ids.append(i)
            model["before"].extend([ids[a],ids[b],n] for a,b,n in bonds)
            model["reagentAtoms"].extend(ids)
            model["participants"].append(dict(label=label,structure=smiles,atoms=ids))
            model["annotations"].append(dict(atom=ids[0],label=label,atoms=ids,kind="reagent"))
            return ids
        if group=="borohydride":
            if "C" not in by_element:return
            donor=hydrogen_donor("[BH4-]",by_element["C"],"Borohydride")
            model.setdefault("chargesBefore",{})[donor[0]]=-1
            addition=("Hydride addition","Borohydride supplies a hydrogen to the carbonyl carbon. The C=O π bond opens to give an alkoxide. Boron-containing byproducts are omitted.")
        else:
            addition=("Carbon–carbon bond formation","The carbon bonded to magnesium attacks the carbonyl carbon. A new C–C bond forms and the carbonyl π bond opens. Coordination of the alkoxide to magnesium is implicit.")
        water=hydrogen_donor("O",by_element["O"],"Workup water")
        stages=transfer_stages(model,water,[],[addition,
            ("Protonation","During aqueous workup the alkoxide oxygen takes a proton from water, forming the alcohol O–H bond. The remaining workup species are omitted.")])
        # A Grignard reagent would be quenched by water. Introduce it only at workup.
        first=stages[0]["model"]
        intermediate_charges(*stages,{**model.get("chargesAfter",{}),gained[by_element["O"]]:-1})
        for phase in ("start","end"):
            first[phase]=[None if i in water else p for i,p in enumerate(first[phase])]
        for phase in ("before","after"):
            first[phase]=[edge for edge in first[phase] if not set(edge[:2]).intersection(water)]
        first["annotations"]=[a for a in first["annotations"] if a["atom"] not in water]
        return stages


def intermediate_charges(first,second,charges):
    """Both sides of a stage boundary show the same charged intermediate."""
    first["model"]["chargesAfter"]=charges
    second["model"]["chargesBefore"]=charges


def planar_intermediate(first,second,carbon):
    neighbors=[b if a==carbon else a for a,b,_ in first["after"] if carbon in (a,b)]
    if len(neighbors)!=3:return
    a,b,c=(np.array(first["end"][i]) for i in neighbors)
    point=np.array(first["end"][carbon])
    normal=np.cross(b-a,c-a)
    if np.linalg.norm(normal)<.001:return
    normal/=np.linalg.norm(normal)
    position=(point-normal*np.dot(point-a,normal)).round(3).tolist()
    first["end"][carbon]=position
    second["start"][carbon]=position


def transfer_stages(model,late_atoms,early_bonds,captions):
    """Use a shared intermediate so the two transfers occur in chemical order."""
    late=set(late_atoms)
    early={frozenset(pair) for pair in early_bonds}
    def delayed(a,b):
        return (a in late or b in late) and frozenset((a,b)) not in early
    middle=[a if i in late else b for i,(a,b) in enumerate(zip(model["start"],model["end"]))]
    middle_bonds=([edge for edge in model["before"] if delayed(*edge[:2])]+
                  [edge for edge in model["after"] if not delayed(*edge[:2])])
    first=dict(model,end=middle,after=middle_bonds)
    second=dict(model,start=middle,before=middle_bonds)
    # Remove atoms omitted from both endpoints of a later stage only from display.
    for scene in (first,second):
        scene["annotations"]=[a for a in model["annotations"] if scene["start"][a["atom"]] or scene["end"][a["atom"]]]
    return [dict(label=label,model=scene,action=action) for (label,action),scene in zip(captions,(first,second))]
