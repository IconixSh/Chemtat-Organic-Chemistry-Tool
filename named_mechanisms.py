"""Atom-conserving teaching scenes scoped to the fixed named-reaction examples."""
from collections import defaultdict
from functools import lru_cache
import numpy as np
from rdkit import Chem


@lru_cache(maxsize=256)
def fragment(smiles, layout):
    mol=Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid teaching fragment {smiles}")
    explicit=Chem.AddHs(mol)
    xyz,spatial=layout(explicit)
    return explicit,xyz,spatial,Chem.MolToSmiles(mol)


def endpoint(spec, layout):
    symbols,coords,bonds,parts=[],[],[],[]
    charges,radicals={},{}
    spatial=True
    for smiles in spec.split("."):
        mol,points,embedded,structure=fragment(smiles,layout)
        spatial &= embedded
        start=len(symbols)
        parts.append(dict(structure=structure,atoms=list(range(start,start+mol.GetNumAtoms()))))
        xyz=points-points.mean(axis=0)
        if coords:
            xyz[:,0]+=max(p[0] for p in coords)+2.3-xyz[:,0].min()
        coords.extend(xyz)
        for atom in mol.GetAtoms():
            i=len(symbols)
            symbols.append(atom.GetSymbol())
            if atom.GetFormalCharge(): charges[i]=atom.GetFormalCharge()
            # Divalent carbon here denotes singlet dichlorocarbene, not two radicals.
            if atom.GetNumRadicalElectrons()==1 and atom.GetSymbol() in ("C","N","O","Br","Cl"):
                radicals[i]=atom.GetNumRadicalElectrons()
        bonds.extend((start+b.GetBeginAtomIdx(),start+b.GetEndAtomIdx(),b.GetBondTypeAsDouble()) for b in mol.GetBonds())
    return symbols,np.array(coords),bonds,parts,charges,radicals,spatial


def correspondence(left,right,order,electrons):
    # Heavy atoms follow occurrence within each element. A permutation documents
    # exceptions explicitly (e.g. a carbonyl oxygen leaving as water).
    def indices(side):
        ids=defaultdict(list)
        for i,s in enumerate(side[0]): ids[s].append(i)
        return ids
    a,b=indices(left),indices(right)
    if {s:len(v) for s,v in a.items()}!={s:len(v) for s,v in b.items()}:
        raise ValueError(f"Unbalanced elements: {left[0]} -> {right[0]}")
    if sum(left[4].values())-electrons!=sum(right[4].values()):
        raise ValueError(f"Unbalanced charge: {left[4]} -> {right[4]}")
    ids={}
    for s,atoms in b.items():
        if s=="H":continue
        permutation=order.get(s,range(len(atoms)))
        if sorted(permutation)!=list(range(len(atoms))): raise ValueError(f"Bad {s} mapping")
        ids.update(zip(atoms,[a[s][i] for i in permutation]))
    def hydrogens(side):
        attached=defaultdict(list)
        for i,j,_ in side[2]:
            if side[0][j]=="H":attached[i].append(j)
            elif side[0][i]=="H":attached[j].append(i)
        return attached
    old,new=hydrogens(left),hydrogens(right)
    for i,j in list(ids.items()):
        ids.update(zip(new[i],old[j]))
    free=[i for i in a["H"] if i not in ids.values()]
    ids.update(zip([i for i in b["H"] if i not in ids], [free[k] for k in order.get("H",range(len(free)))]))
    if sorted(ids.values())!=list(range(len(left[0]))):raise ValueError("Incomplete atom mapping")
    return ids


def transfer_path(start,end,before,after):
    """Keep intact bonds near their endpoint lengths as fragments approach.

    These are constrained teaching keyframes, not molecular dynamics.
    """
    initial={tuple(sorted((a,b))) for a,b,_ in before}
    final={tuple(sorted((a,b))) for a,b,_ in after}
    edges=sorted(initial & final)
    if not edges:
        return []
    a,b=np.array(edges).T
    lengths=lambda xyz: np.linalg.norm(xyz[b]-xyz[a],axis=1)
    old,new=lengths(start),lengths(end)
    frames=[start.round(3).tolist()]
    for f in np.arange(1,12)/12:
        xyz=start*(1-f)+end*f
        target=old*(1-f)+new*f
        for _ in range(20):
            delta=xyz[b]-xyz[a]
            correction=.23*delta*(1-target/np.maximum(lengths(xyz),1e-6))[:,None]
            np.add.at(xyz,a,correction)
            np.add.at(xyz,b,-correction)
        frames.append(xyz.round(3).tolist())
    frames.append(end.round(3).tolist())
    return frames


def make_scene(before,after,order,layout,electrons):
    left,right=endpoint(before,layout),endpoint(after,layout)
    ids=correspondence(left,right,order,electrons)
    symbols,start,bonds,parts,charges,radicals,spatial=left
    end=np.empty_like(start)
    for i,j in ids.items():end[j]=right[1][i]
    # Fit the persistent scaffold without reflecting stereochemistry.
    core=[ids[i] for i in right[3][0]["atoms"] if ids[i] in parts[0]["atoms"] and symbols[ids[i]]!="H"]
    if len(core)<3:
        core.extend(ids[i] for i in right[3][0]["atoms"] if ids[i] in parts[0]["atoms"] and symbols[ids[i]]=="H")
    if core:
        x,y=start[core],end[core]
        u,_,vt=np.linalg.svd((y-y.mean(0)).T@(x-x.mean(0)))
        if np.linalg.det(u@vt)<0:u[:,-1]*=-1
        end=(end-y.mean(0))@(u@vt)+x.mean(0)
    products=[dict(structure=p["structure"],atoms=[ids[i] for i in p["atoms"]]) for p in right[3]]
    final_bonds=[[ids[i],ids[j],n] for i,j,n in right[2]]
    # Orient incoming groups to preserve the geometry of their retained atoms.
    for part in parts[1:]:
        kept=[i for i in part["atoms"] if i in products[0]["atoms"]]
        if len(kept)<2:continue
        x,y=start[kept],end[kept]
        u,_,vt=np.linalg.svd((x-x.mean(0)).T@(y-y.mean(0)))
        if np.linalg.det(u@vt)<0:u[:,-1]*=-1
        idx=part["atoms"]
        center=start[idx].mean(0)
        rotated=(start[idx]-center)@(u@vt)+center
        rotated[:,0]+=start[idx,0].min()-rotated[:,0].min()
        start[idx]=rotated
    return dict(symbols=symbols,start=start.round(3).tolist(),end=end.round(3).tolist(),
                spatial=bool(spatial and right[6]),before=[list(edge) for edge in bonds],
                after=final_bonds,participants=parts,path=transfer_path(start,end,bonds,final_bonds),
                chargesBefore=charges,chargesAfter={ids[i]:q for i,q in right[4].items()},
                radicalsBefore=radicals,radicalsAfter={ids[i]:q for i,q in right[5].items()},
                productStructure=products[0]["structure"],productAtoms=products[0]["atoms"],
                coproducts=products[1:],reagentAtoms=[i for p in parts[1:] for i in p["atoms"]])


def carry_orientation(previous,scene):
    """Keep the shared intermediate facing the same way on either side of a pause."""
    reactant=scene["participants"][0]
    if previous["productStructure"]!=reactant["structure"]:
        return
    source=np.array(scene["start"])[reactant["atoms"]]
    target=np.array(previous["end"])[previous["productAtoms"]]
    # Only align equal atom orders. A matching canonical name alone cannot
    # establish atom correspondence after a differently ordered SMILES.
    if not np.allclose(np.linalg.norm(source[:,None]-source,axis=2),
                       np.linalg.norm(target[:,None]-target,axis=2),atol=.03):
        return
    u,_,vt=np.linalg.svd((source-source.mean(0)).T@(target-target.mean(0)))
    if np.linalg.det(u@vt)<0:u[:,-1]*=-1
    def orient(points):
        return ((np.array(points)-source.mean(0))@(u@vt)+target.mean(0)).round(3).tolist()
    for field in ("start","end"):
        scene[field]=orient(scene[field])
    scene["path"]=[orient(points) for points in scene["path"]]


def named_stages(key,layout,*,chain="CCC",acid="CC",alkyl="C",collect=None):
    stages=[]
    def add(title,reagent,explanation,before,after,electrons=0,**order):
        if collect is not None:
            collect.append((title,reagent,explanation,before,after,dict(order,electrons=electrons)))
            return
        try:
            scene=make_scene(before,after,order,layout,electrons)
            if stages:
                carry_orientation(stages[-1]["model"],scene)
            if electrons:
                scene["electronChange"]=electrons
        except ValueError as exc:
            raise ValueError(f"{key} / {title}: {exc}") from exc
        stages.append(dict(label=title,reagent=reagent,action=explanation,model=scene))

    if key in ("aldol-addition","acetophenone-aldol"):
        crossed=key=="acetophenone-aldol"
        r="c1ccccc1" if crossed else "C"
        add("Enolate formation","OH⁻","Hydroxide removes an α hydrogen from ethanal. The enolate shares its negative charge between carbon and oxygen. The carbon-centred form is shown.",
            "CC=O.[OH-]","[CH2-]C=O.O")
        add("Carbon–carbon bond formation","Benzaldehyde" if crossed else "A second ethanal",
            "The enolate carbon attacks the other carbonyl carbon. The C=O π electrons move onto oxygen, giving an alkoxide.",
            "[CH2-]C=O.O=C"+r,"O=CCC([O-])"+r,C=[1,0]+list(range(2,9 if crossed else 4)))
        add("Proton transfer","H₂O","Water protonates the alkoxide. Hydroxide is regenerated and a β-hydroxy aldehyde forms.",
            "O=CCC([O-])"+r+".O","O=CCC(O)"+r+".[OH-]")
        if crossed:
            add("Remove the α proton","OH⁻ / heat","Hydroxide forms another enolate. Heating favours dehydration.",
                "O=CCC(O)c1ccccc1.[OH-]","O=C[CH-]C(O)c1ccccc1.O")
            add("Elimination","Heat","The enolate forms a C=C bond and expels hydroxide, producing a conjugated aldehyde.",
                "O=C[CH-]C(O)c1ccccc1","O=CC=Cc1ccccc1.[OH-]")
    elif key in ("named-58","named-59","named-73","carbonyl-deoxygenation"):
        tail={"named-58":"O","named-59":"Nc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]",
              "named-73":"NC(N)=O","carbonyl-deoxygenation":"N"}[key]
        add("Nitrogen addition",{"named-58":"Hydroxylamine","named-59":"2,4-DNPH","named-73":"Semicarbazide","carbonyl-deoxygenation":"Hydrazine"}[key],
            "The terminal nitrogen attacks the carbonyl carbon. The C=O π bond opens and oxygen gains negative charge.",
            "CC(C)=O.N"+tail,"CC(C)([O-])[NH2+]"+tail)
        add("Proton exchange","Solvent relay","Solvent transfers a proton from nitrogen to oxygen. The relay is condensed into one transfer.",
            "CC(C)([O-])[NH2+]"+tail,"CC(C)(O)N"+tail)
        add("Condensation","Proton transfer and water loss","The nitrogen lone pair forms C=N as the original oxygen leaves in water. Proton exchanges are combined.",
            "CC(C)(O)N"+tail,"CC(C)=N"+tail+".O",O=list(range(1,tail.count("O")+1))+[0])
        if key=="carbonyl-deoxygenation":
            add("Hydrazone deprotonation","OH⁻","Base removes a terminal N–H proton. The carbon-centred resonance form is shown.",
                "CC(C)=NN.[OH-]","C[C-](C)N=N.O")
            add("Protonate carbon","Water","Solvent protonates carbon to form the diazene.","C[C-](C)N=N.O","CC(C)N=N.[OH-]")
            add("Nitrogen loss","OH⁻ / heat","Deprotonation enables loss of nitrogen gas. The C–N bonding pair remains on carbon.",
                "CC(C)N=N.[OH-]","C[CH-]C.N#N.O")
            add("Final proton transfer","Water","Solvent protonates the carbon anion to give propane.","C[CH-]C.O","CCC.[OH-]")
    elif key=="methyl-ester":
        add("Carbonyl activation","H₃O⁺","Protonating the carbonyl oxygen makes the carbon more susceptible to attack.",
            f"{acid}(=O)O.[OH3+]",f"{acid}(=[OH+])O.O")
        add("Alcohol addition","Methanol" if alkyl=="C" else "Alcohol","The alcohol donates an oxygen lone pair to form a tetrahedral intermediate.",
            f"{acid}(=[OH+])O.O{alkyl}",f"{acid}(O)(O)[OH+]{alkyl}")
        add("Prepare a leaving group","Solvent relay","A proton moves through solvent to the acid hydroxyl group so it can leave as water.",
            f"{acid}(O)(O)[OH+]{alkyl}",f"{acid}(O)([OH2+])O{alkyl}")
        add("Water loss","Protonated intermediate","The carbonyl reforms and water departs. The alcohol oxygen stays in the ester.",
            f"{acid}(O)([OH2+])O{alkyl}",f"{acid}(=[OH+])O{alkyl}.O",O=[0,2,1])
        add("Regenerate the acid","Water","Water removes the extra proton from the carbonyl oxygen.",
            f"{acid}(=[OH+])O{alkyl}.O",f"{acid}(=O)O{alkyl}.[OH3+]")
    elif key=="named-66":
        add("Activate the alcohol","HCl / ZnCl₂","Acid converts hydroxyl into a water leaving group. Zinc chloride can also activate oxygen as a Lewis acid. Its coordination is omitted.",
            "CC(C)(C)O.Cl","CC(C)(C)[OH2+].[Cl-]")
        add("Ionisation","Protonated alcohol","Water takes the bonding electron pair and leaves a tertiary carbocation.",
            "CC(C)(C)[OH2+]","C[C+](C)C.O")
        add("Chloride capture","Cl⁻","Chloride donates an electron pair to the positively charged carbon.","C[C+](C)C.[Cl-]","CC(C)(C)Cl")

    elif key in ("homocoupling","named-6","named-7"):
        x="Cl" if key=="homocoupling" else "Br"
        a="CC" if key=="homocoupling" else "c1ccccc1"
        b="c1ccccc1" if key=="named-6" else "CC"
        def radical(group):
            return "[c]1ccccc1" if group.startswith("c") else "C[CH2]"
        for n,group in enumerate((a,b),1):
            add(f"Electron transfer {n}","Na in dry ether",
                "Sodium supplies an electron. The carbon–halogen bond splits, giving a radical and a halide ion. Dry ether is the solvent. This illustrates one possible coupling pathway.",
                group+x+".[Na]",radical(group)+".["+x+"-].[Na+]")
        add("Radical coupling","Carbon radicals","The unpaired electrons form a C–C bond. Mixed halides can also give other coupling products.",
            radical(a)+"."+radical(b),a+"-"+b,C=([0,1,3,2] if a=="CC" else [1,2,3,4,5,0]+([6,7,8,9,10,11] if b!="CC" else [7,6])))
    elif key in ("named-74","alkane-bromination","named-57","benzylic-bromination","radical-hbr"):
        add("Initiation","ROOR / heat" if key=="radical-hbr" else "Br₂ / light" if key=="alkane-bromination" else "Radical initiation",
            "The weak peroxide bond splits evenly to give two radicals. A small peroxide represents the initiator." if key=="radical-hbr" else
            "Light or a radical initiator starts the chain. The Br–Br bond splits evenly, leaving one electron on each bromine.",
            "COOC" if key=="radical-hbr" else "BrBr","C[O].[O]C" if key=="radical-hbr" else "[Br].[Br]")
        if key=="radical-hbr":
            add("Generate bromine radical","HBr","The oxygen radical abstracts hydrogen from HBr, releasing a bromine radical.","C[O].Br","CO.[Br]")
            add("Radical addition","Br•","Bromine adds at the terminal carbon, placing the radical on the more substituted carbon.","C=CC.[Br]","C(Br)[CH]C")
            add("Hydrogen abstraction","HBr","The carbon radical takes H from HBr, regenerating a bromine radical.","C(Br)[CH]C.Br","C(Br)CC.[Br]")
        else:
            r={"alkane-bromination":"C","named-57":"C=C","benzylic-bromination":"c1ccccc1"}[key]
            add("Hydrogen abstraction","Br•","A bromine radical takes a hydrogen atom, leaving a carbon radical."+
                (" Resonance stabilises this radical." if r!="C" else ""),r+"C.[Br]",r+"[CH2].Br")
            if r!="C":
                add("Replenish bromine","N-bromosuccinimide","NBS reacts with HBr to supply a low concentration of bromine. This stage shows the net exchange.",
                    "O=C1CCC(=O)N1Br.Br","O=C1CCC(=O)N1.BrBr")
            add("Bromine transfer","Br₂","The carbon radical takes one Br atom. The other Br radical can continue the chain.",
                r+"[CH2].BrBr",r+"CBr.[Br]")
    elif key in ("named-53","named-52","aniline-bromination","named-50","named-14","arene-acylation","arene-formylation"):
        if key=="named-50":
            add("Generate the electrophile","HNO₃ / H₂SO₄","Sulfuric acid protonates nitric acid. Loss of water generates the nitronium ion.",
                "O=[N+]([O-])O.OS(=O)(=O)O","O=[N+]=O.O.[O-]S(=O)(=O)O")
            add("Meta attack","NO₂⁺","The aldehyde withdraws electron density. Meta attack avoids placing positive charge at the carbon bearing the aldehyde in the resonance contributors.",
                "O=Cc1ccccc1.O=[N+]=O","O=CC1=C[CH]([N+](=O)[O-])[CH+]C=C1")
            add("Restore aromaticity","HSO₄⁻","Hydrogensulfate removes the proton at the attack site. The bonding electrons restore the aromatic ring.",
                "O=CC1=C[CH]([N+](=O)[O-])[CH+]C=C1.[O-]S(=O)(=O)O","O=Cc1cc([N+](=O)[O-])ccc1.OS(=O)(=O)O")
        elif key in ("named-14","arene-acylation","arene-formylation"):
            if key=="named-14":
                electrophile,group="C[CH+]C","C(C)C"
                add("Polarise the C–Cl bond","AlCl₃","Aluminium chloride accepts chloride. The ion pair represents the strongly polarised alkylating species.",
                    "CC(C)Cl.[Al](Cl)(Cl)Cl","C[CH+]C.[Al-](Cl)(Cl)(Cl)Cl")
            elif key=="arene-acylation":
                electrophile,group="CC#[O+]","C(C)=O"
                add("Form an acylium ion","AlCl₃","The Lewis acid binds chloride. Resonance stabilises the acylium ion.",
                    "CC(=O)Cl.[Al](Cl)(Cl)Cl","CC#[O+].[Al-](Cl)(Cl)(Cl)Cl")
            else:
                electrophile,group="C#[O+]","C=O"
                add("Activate carbon monoxide","CO / HCl / AlCl₃ / CuCl","CO supplies the new carbon. HCl supplies hydrogen. The Lewis acids promote formylation. The formyl cation is a simplified electrophile equivalent.",
                    "[C-]#[O+].Cl.[Al](Cl)(Cl)Cl","C#[O+].[Al-](Cl)(Cl)(Cl)Cl")
            sigma="C1=CC=C[CH+]C1"+group
            add("Electrophilic attack",electrophile=="C#[O+]" and "Formyl equivalent" or "Activated electrophile",
                "Benzene supplies a π electron pair to the electrophile. One resonance contributor of the non-aromatic σ complex is shown.",
                "c1ccccc1."+electrophile,sigma,C=list(range(6))+([7,6,8] if key=="named-14" else [7,6] if key=="arene-acylation" else [6]))
            add("Restore aromaticity","AlCl₄⁻","Loss of a proton restores aromaticity. The product is shown free after workup. Coordination to the Lewis acid is omitted.",
                sigma+".[Al-](Cl)(Cl)(Cl)Cl","c1ccccc1"+group+".Cl.[Al](Cl)(Cl)Cl")
        else:
            prefix={"named-53":"CO","named-52":"O","aniline-bromination":"N"}[key]
            for location,arene,sigma,product in [
                ("para","c1ccccc1","C1=C[CH+]C(Br)C=C1","c1ccc(Br)cc1"),
                ("ortho","c1ccc(Br)cc1","C1C(Br)[CH+]C(Br)=CC=1","c1c(Br)cc(Br)cc1"),
                ("second ortho","c1c(Br)cc(Br)cc1","C1=C(Br)C=C(Br)[CH+]C1Br","c1c(Br)cc(Br)cc1Br")]:
                add("Attack at the "+location+" position","Br₂","The substituent donates electron density to the ring. The ring attacks polarised Br₂ and bromide departs.",
                    prefix+arene+".BrBr",prefix+sigma+".[Br-]",**({"Br":[1,0,2]} if location=="ortho" else {}))
                add("Restore aromaticity","Proton transfer","Loss of the proton restores the aromatic π system. HBr is shown as the net byproduct.",
                    prefix+sigma+".[Br-]",prefix+product+".Br")
                if key=="named-53":break
    elif key=="diazotization":
        add("Generate nitrous acid","NaNO₂ / H⁺","Nitrite accepts a proton from hydronium. Sodium is a spectator.","[O-]N=O.[OH3+]","ON=O.O")
        add("Nitrosating agent","Aqueous acid","Further protonation and loss of water produce the nitrosonium electrophile.",
            "ON=O.[OH3+]","N#[O+].O.O",O=[1,0,2])
        add("N–N bond formation","NO⁺","The nitrogen lone pair of aniline attacks the electrophilic nitrogen.",
            "c1ccccc1N.N#[O+]","c1ccccc1[NH2+]N=O")
        add("Proton exchanges","Water","Water removes a proton. Solvent-mediated tautomerisation gives the diazohydroxide. These transfers are combined.",
            "c1ccccc1[NH2+]N=O.O","c1ccccc1N=NO.[OH3+]")
        add("Diazonium formation","H₃O⁺","Protonation turns the hydroxyl into a water leaving group. The N–N bond becomes triple.",
            "c1ccccc1N=NO.[OH3+]","c1ccccc1[N+]#N.O.O")
    elif key in ("named-1","diazo-cl"):
        add("Electron transfer and nitrogen loss","Cu / HCl" if key=="named-1" else "CuCl",
            "Copper supplies an electron to the diazonium ion. The C–N bond breaks to release stable nitrogen gas. Copper ligands are omitted in this simplified redox cycle.",
            "c1ccccc1[N+]#N.[Cu+]","c1cccc[c]1.N#N.[Cu+2]")
        add("Chlorine transfer","Copper chloride","The aryl radical gains chlorine from a copper chloride species. Copper returns to oxidation state +1. The copper cycle is schematic.",
            "c1cccc[c]1.[Cu+2].[Cl-]","c1ccccc1Cl.[Cu+]")
    elif key=="aryl-fluoride":
        add("Fluoride transfer · formal split","HBF₄ / heat","The diazonium salt contains tetrafluoroborate. The separated fluoride illustrates atom accounting only. No free fluoride intermediate is implied.",
            "c1ccccc1[N+]#N.F[B-](F)(F)F","c1ccccc1[N+]#N.[F-].B(F)(F)F")
        add("Thermal decomposition","Heat","Nitrogen leaves and tetrafluoroborate supplies fluorine. The net transfer releases boron trifluoride.",
            "c1ccccc1[N+]#N.[F-].B(F)(F)F","c1ccccc1F.N#N.B(F)(F)F")
    elif key=="diazo-h":
        add("Reductive nitrogen loss","Hypophosphorous acid","The reducing agent supplies an electron. Nitrogen gas leaves, forming an aryl radical. The phosphorus radical is represented schematically.",
            "c1ccccc1[N+]#N.[PH2](=O)[O-]","c1cccc[c]1.N#N.[PH2](=O)[O]")
        add("Hydrogen transfer","H₃PO₂","The aryl radical takes hydrogen from a P–H bond. Further phosphorus chemistry is omitted.",
            "c1cccc[c]1.[PH2](=O)O","c1ccccc1.[PH](=O)O")
    elif key in ("fluoride-exchange","nitrite-substitution"):
        nitrite=key=="nitrite-substitution"
        add("Halide displacement","Silver nitrite" if nitrite else "Silver fluoride",
            ("Nitrite bonds through nitrogen in this example, giving a nitroalkane." if nitrite else "Fluoride replaces bromide at the primary carbon.")+" Silver favours removal of bromide.",
            "CCCBr.[O-]N=O" if nitrite else "CCBr.[F-]",
            "CCC[N+]([O-])=O.[Br-]" if nitrite else "CCF.[Br-]")
        add("Silver bromide precipitation","Ag⁺","Silver removes bromide as a precipitate, helping drive the exchange. One AgBr unit represents the solid.",
            ("CCC[N+]([O-])=O" if nitrite else "CCF")+".[Br-].[Ag+]",
            ("CCC[N+]([O-])=O" if nitrite else "CCF")+".[Ag]Br")
    elif key=="named-84":
        add("First halogen exchange","SbF₃","Antimony fluoride supplies fluoride in exchange for one chlorine. The antimony species show net halogen accounting.",
            "CC(Cl)Cl.F[Sb](F)F","CC(F)Cl.Cl[Sb](F)F",Cl=[1,0])
        add("Second halogen exchange","Antimony halide","Another fluoride replaces the remaining chlorine. This is an overall exchange, with catalyst speciation omitted.",
            "CC(F)Cl.Cl[Sb](F)F","CC(F)F.Cl[Sb](Cl)F",Cl=[1,0])
    elif key=="hydroboration-oxidation":
        add("Concerted hydroboration","BH₃ in THF","Boron bonds to the less substituted carbon as hydrogen transfers to the other carbon from the same face. THF stabilises borane. One alkyl group is followed.",
            "C="+chain[1:]+".B",f"B{chain}")
        add("Activate peroxide","H₂O₂ / OH⁻","Hydroxide removes a proton from peroxide, making a nucleophile.","OO.[OH-]","[O-]O.O")
        add("Peroxide attack","HOO⁻","The peroxide oxygen donates a lone pair to electron-deficient boron.",f"B{chain}.[O-]O",f"[BH2-]({chain})OO")
        add("Alkyl migration","Peroxyborate","The carbon group migrates from boron to oxygen as the O–O bond breaks, releasing hydroxide.",f"[BH2-]({chain})OO",f"BO{chain}.[OH-]")
        add("Release the alcohol","Water","Hydrolysis replaces the O–B bond with O–H. The oxygen from peroxide stays in the alcohol. Further boron oxidation is omitted.",
            f"BO{chain}.O",f"O{chain}.BO")
    elif key in ("kolbe-schmitt","reimer-tiemann","named-47"):
        add("Activate phenol","OH⁻","Hydroxide removes the phenolic proton. Phenoxide donates electron density into the ortho and para positions.",
            "Oc1ccccc1.[OH-]","[O-]c1ccccc1.O")
        if key=="kolbe-schmitt":
            add("Ortho carboxylation","CO₂ / heat","An ortho carbon attacks the carbon of CO₂. Proton exchange restores aromaticity. Sodium coordination and proton relays are condensed.",
                "[O-]c1ccccc1.O=C=O","Oc1ccccc1C(=O)[O-]")
            add("Acid workup","H₃O⁺","Hydronium protonates the carboxylate to form salicylic acid.",
                "Oc1ccccc1C(=O)[O-].[OH3+]","Oc1ccccc1C(=O)O.O")
        elif key=="reimer-tiemann":
            add("Form dichlorocarbene","CHCl₃ / OH⁻","Base removes the chloroform proton. Chloride loss produces neutral dichlorocarbene. Its lone pair is omitted.",
                "ClC(Cl)Cl.[OH-]","Cl[C]Cl.[Cl-].O")
            add("Ortho attack","Dichlorocarbene","The electron-rich ring attacks the carbene carbon. Proton redistribution restores aromaticity.",
                "[O-]c1ccccc1.Cl[C]Cl","[O-]c1ccccc1C(Cl)Cl")
            add("Hydrolysis","Aqueous base","Water and base convert the dichloromethyl group into an aldehyde. Both displacement events are combined.",
                "[O-]c1ccccc1C(Cl)Cl.[OH-].[OH-]","[O-]c1ccccc1C=O.[Cl-].[Cl-].O")
            add("Protonation","H₃O⁺","Acid workup restores the phenolic hydroxyl group.","[O-]c1ccccc1C=O.[OH3+]","Oc1ccccc1C=O.O")
        else:
            add("Azo coupling","Benzenediazonium ion","The para carbon attacks the terminal nitrogen. The N–N triple bond becomes double. Loss of a proton restores aromaticity. Proton transfers are combined.",
                "[O-]c1ccccc1.N#[N+]c1ccccc1","Oc1ccc(N=Nc2ccccc2)cc1",C=[0,1,2,3,6,7,8,9,10,11,4,5])
    elif key=="named-37":
        add("Hydroxide attack","OH⁻","Hydroxide adds to one benzaldehyde molecule, giving a tetrahedral anion.",
            "c1ccccc1C=O.[OH-]","c1ccccc1C([O-])O")
        add("Hydride transfer","Second benzaldehyde","As the first carbonyl reforms, its hydrogen transfers with its bonding pair to a second aldehyde. One molecule is oxidised and the other reduced.",
            "c1ccccc1C([O-])O.c1ccccc1C=O","c1ccccc1C(=O)O.c1ccccc1C[O-]")
        add("Acid–base exchange","Benzoic acid","The alkoxide takes a proton from benzoic acid. Benzyl alcohol and benzoate form together.",
            "c1ccccc1C[O-].c1ccccc1C(=O)O","c1ccccc1CO.c1ccccc1C(=O)[O-]")
    elif key=="haloform":
        for i in range(3):
            group="CC(=O)C"+"(I)"*i
            enolate="CC(=O)"+["[CH2-]","[CH-]","[C-]"][i]+"(I)"*i
            add("Enolate formation","OH⁻","Base removes an α hydrogen. Each iodine substituent makes the remaining α hydrogens more acidic.",
                group+".[OH-]",enolate+".O")
            add(f"Iodination {i+1} of 3","I₂","The enolate attacks iodine and releases iodide.",enolate+".II",group+"I.[I-]")
        add("Acyl cleavage","OH⁻","Hydroxide adds and the tetrahedral intermediate collapses. Three iodines stabilise the departing carbon anion.",
            "CC(=O)C(I)(I)I.[OH-]","CC(=O)O.[C-](I)(I)I")
        add("Proton transfer","Acetic acid","The triiodomethyl anion takes a proton. Yellow iodoform forms alongside acetate.",
            "[C-](I)(I)I.CC(=O)O","C(I)(I)I.CC(=O)[O-]")
    elif key=="hofmann":
        add("N-bromination","Hypobromite","The amide nitrogen takes bromine. Proton exchange gives hydroxide.","CC(=O)N.[O-]Br","CC(=O)NBr.[OH-]")
        add("Deprotonation","OH⁻","Hydroxide removes the remaining N–H proton.","CC(=O)NBr.[OH-]","CC(=O)[N-]Br.O")
        add("Rearrangement","N-bromoamide anion","Methyl migrates to nitrogen as bromide leaves, giving an isocyanate.","CC(=O)[N-]Br","CN=C=O.[Br-]")
        add("Hydrolysis","Water","Water adds to the isocyanate. Proton transfer gives the carbamic acid equivalent.","CN=C=O.O","CNC(=O)O")
        add("Decarboxylation","Carbamic acid","Carbon dioxide leaves. The amine has one carbon fewer than the starting amide.","CNC(=O)O","CN.O=C=O")
    elif key=="named-43":
        add("N-alkylation","Potassium phthalimide","The nitrogen anion displaces bromide from the primary carbon. Potassium is a spectator.",
            "CCBr.[N-]1C(=O)c2ccccc2C1=O","CCN1C(=O)c2ccccc2C1=O.[Br-]")
        add("Release the amine","Hydrolytic cleavage","Both acyl–nitrogen bonds are hydrolysed. Proton transfer and neutralisation are grouped to show the free amine.",
            "CCN1C(=O)c2ccccc2C1=O.O.O","CCN.OC(=O)c1ccccc1C(=O)O",O=[2,0,1,3])
    elif key=="named-46":
        add("Sulfonylation","Benzenesulfonyl chloride","The amine nitrogen attacks sulfur and chloride leaves. Proton loss gives a sulfonamide.",
            "CCN.O=S(=O)(Cl)c1ccccc1","CCNS(=O)(=O)c1ccccc1.Cl")
        add("Base test","OH⁻","The remaining N–H is acidic. Hydroxide converts the sulfonamide to its soluble anion.",
            "CCNS(=O)(=O)c1ccccc1.[OH-]","CC[N-]S(=O)(=O)c1ccccc1.O")
        add("Acidification","H₃O⁺","Protonation regenerates the neutral sulfonamide.",
            "CC[N-]S(=O)(=O)c1ccccc1.[OH3+]","CCNS(=O)(=O)c1ccccc1.O")
    elif key=="cumene-process":
        add("Autoxidation","O₂","A radical chain replaces the benzylic C–H bond with C–OOH. This shows the overall oxygen uptake.",
            "CC(C)c1ccccc1.O=O","CC(C)(OO)c1ccccc1")
        add("Activate the peroxide","H₃O⁺","Protonation makes the terminal oxygen a water leaving group.",
            "CC(C)(OO)c1ccccc1.[OH3+]","CC(C)(O[OH2+])c1ccccc1.O")
        add("Phenyl migration","Protonated hydroperoxide","The phenyl group migrates to oxygen as the O–O bond breaks. Water leaves.",
            "CC(C)(O[OH2+])c1ccccc1","CC(C)=[O+]c1ccccc1.O")
        add("Hydrolytic cleavage","Water","Water attacks the electrophilic carbon. Proton exchange and cleavage give phenol and acetone, regenerating acid.",
            "CC(C)=[O+]c1ccccc1.O.O","Oc1ccccc1.CC(C)=O.[OH3+]",C=[3,4,5,6,7,8,0,1,2])
    elif key=="named-23":
        add("Hydration to an enol","HgSO₄ / H₂SO₄ / H₂O","Mercury(II) activates the triple bond for water attack. The net Markovnikov addition is shown with mercury coordination omitted.",
            "C#CC.O","C=C(O)C")
        add("Protonate the enol","H₃O⁺","Protonation at carbon allows the oxygen lone pair to form the carbonyl.",
            "C=C(O)C.[OH3+]","CC(=[OH+])C.O")
        add("Release the ketone","Water","Water takes the oxygen proton, regenerating hydronium.","CC(=[OH+])C.O","CC(=O)C.[OH3+]")
    elif key=="hvz":
        add("Acyl bromide formation","PBr₃","An acid hydroxyl group is replaced by bromine. One transfer from PBr₃ is shown in net form.",
            "CC(=O)O.P(Br)(Br)Br","CC(=O)Br.OP(Br)Br")
        add("Enolisation","Acid catalyst","Proton exchange in acid converts the acyl bromide into its enol. The proton relay is condensed.","CC(=O)Br","C=C(O)Br")
        add("α bromination","Br₂","The enol attacks bromine. Carbonyl reformation and loss of a proton produce the α-bromo acyl bromide.",
            "C=C(O)Br.BrBr","C(Br)C(=O)Br.Br",Br=[1,0,2])
        add("Hydrolysis","Water","Water replaces acyl bromide with hydroxyl. The α bromine stays attached.",
            "C(Br)C(=O)Br.O","C(Br)C(=O)O.Br")
    elif key in ("named-31","named-45"):
        add("Hydroxide addition","Alkaline solution","Hydroxide adds to ethanal to form a tetrahedral anion.",
            "CC=O.[OH-]","CC([O-])O")
        add("Oxidation half-reaction","OH⁻","The hydrated aldehyde loses two electrons and forms acetate. Proton transfers are combined.",
            "CC([O-])O.[OH-].[OH-]","CC(=O)[O-].O.O",electrons=-2)
        if key=="named-31":
            add("Silver mirror","Diamminesilver(I)","Two Ag(I) ions accept the electrons and deposit silver. Ammonia ligands are omitted. Both half-reactions occur together.",
                "CC(=O)[O-].[Ag+].[Ag+]","CC(=O)[O-].[Ag].[Ag]",electrons=2)
        else:
            add("Copper(I) oxide precipitate","Alkaline Cu²⁺ / tartrate","Two copper ions accept the electrons and form red Cu₂O. One formula unit represents the solid. Tartrate keeps Cu(II) in solution and is omitted.",
                "CC(=O)[O-].[Cu+2].[Cu+2].[OH-].[OH-]","CC(=O)[O-].[Cu]O[Cu].O",electrons=2)
    elif key=="named-35":
        add("Cyclic manganate ester","Cold dilute permanganate","Two oxygen atoms add to the same face of the alkene. A cyclic ester represents the reduced manganese species.",
            "C=CC.[O-][Mn](=O)(=O)=O","C1C(C)O[Mn](=O)([O-])O1")
        add("Hydrolysis","Water","Water cleaves the two Mn–O links, leaving both oxygens on the diol. Later manganese redox chemistry is omitted.",
            "C1C(C)O[Mn](=O)([O-])O1.O.O","C(O)C(C)O.O[Mn](=O)([O-])O",O=[3,0,4,1,2,5])
    elif key=="named-38":
        add("Locate the reacting group","Soda lime","Follow the hydroxide towards the carboxylate end. CaO supports the heated mixture. This approach illustrates the reacting atoms, not a proposed intermediate.",
            "CCC(=O)[O-].[OH-]","CCC(=O)[O-].[OH-]")
        approach=stages[-1]["model"]
        for i in approach["reagentAtoms"]:
            approach["start"][i][0]+=3
        approach["path"]=[]
        add("Decarboxylation · net change","NaOH / CaO, heat","The hydroxide hydrogen replaces the carboxyl group. Carbonate is shown for atom accounting. The solid-state mechanism is unresolved.",
            "CCC(=O)[O-].[OH-]","CC.O=C([O-])[O-]")
    elif key=="named-39":
        add("Anodic oxidation","Anode","Each acetate loses one electron to the anode to form a carboxyl radical.",
            "CC(=O)[O-].CC(=O)[O-]","CC(=O)[O].CC(=O)[O]",electrons=-2)
        add("Decarboxylation","Acetoxy radicals","Both radicals lose carbon dioxide, leaving methyl radicals.",
            "CC(=O)[O].CC(=O)[O]","[CH3].[CH3].O=C=O.O=C=O",C=[0,2,1,3])
        add("Radical coupling","Methyl radicals","The two unpaired electrons form a carbon–carbon bond.","[CH3].[CH3]","CC")
    elif key=="named-40":
        add("Carbene formation","Chloroform / hydroxide","Hydroxide removes the chloroform proton. Chloride loss gives dichlorocarbene. The two events are combined.",
            "ClC(Cl)Cl.[OH-]","Cl[C]Cl.[Cl-].O")
        add("Nitrogen attack","Primary amine","Nitrogen attacks the electron-poor carbene. Proton transfer gives the dichloromethyl amine.",
            "CCN.Cl[C]Cl","CCNC(Cl)Cl")
        add("Elimination","OH⁻ in ethanol","Base removes a proton and chloride leaves, forming a C=N bond.",
            "CCNC(Cl)Cl.[OH-]","CCN=CCl.O.[Cl-]")
        add("Second elimination","OH⁻","Further elimination gives the charge-separated isocyanide structure.",
            "CCN=CCl.[OH-]","CC[N+]#[C-].O.[Cl-]")
    elif key in ("named-42","named-49"):
        if key=="named-42":
            add("Hydride delivery","DIBAL-H","Lewis-acidic aluminium coordinates nitrogen and transfers hydride to carbon. The two bulky alkyl ligands are represented by methyl groups.",
                "CCC#N.C[AlH]C","CCC=N[Al](C)C")
            add("Hydrolyse the Al–N bond","Water","Water releases the imine. Aluminium workup is simplified.",
                "CCC=N[Al](C)C.O","CCC=N.O[Al](C)C")
        else:
            add("Partial reduction","SnCl₂ / HCl","Tin(II) supplies two electrons and acid supplies protons. The iminium salt is shown without tin ligands or chloride.",
                "CCC#N.[Sn+2].[OH3+].[OH3+].[OH3+]","CCC=[NH2+].[Sn+4].O.O.O")
        add("Water addition","Water","Water attacks the imine carbon. Proton transfers give a carbinolamine.",
            ("CCC=N" if key=="named-42" else "CCC=[NH2+]")+".O",
            "CCC(O)N" if key=="named-42" else "CCC(O)[NH3+]")
        add("Carbonyl formation","Hydrolysis","Oxygen forms the carbonyl as the C–N bond breaks. Proton transfers are grouped.",
            "CCC(O)N" if key=="named-42" else "CCC(O)[NH3+]","CCC=O.N" if key=="named-42" else "CCC=O.[NH4+]")
    elif key=="sulfanilic":
        add("Acid–base reaction","H₂SO₄","The nitrogen lone pair accepts a proton from sulfuric acid.",
            "Nc1ccccc1.OS(=O)(=O)O","[NH3+]c1ccccc1.[O-]S(=O)(=O)O")
        add("Sulfonation","Heat","Heating gives para sulfonation and water loss. This net stage omits sulfur intermediates and shows the neutral drawing of sulfanilic acid.",
            "[NH3+]c1ccccc1.[O-]S(=O)(=O)O","Nc1ccc(S(=O)(=O)O)cc1.O",O=[1,2,3,0])
    elif key=="acylation":
        add("Phenolic oxygen attack","Acetic anhydride","The phenolic oxygen attacks the acetyl carbonyl. The π electrons move to its oxygen. Acid activation is implicit.",
            "O=C(O)c1ccccc1O.CC(=O)OC(C)=O","O=C(O)c1ccccc1[OH+]C(C)([O-])OC(C)=O",C=[0,1,2,3,4,5,6,8,7,9,10])
        add("Acetate departure","Tetrahedral intermediate","The carbonyl reforms, breaking the acyl–oxygen bond to acetate.",
            "O=C(O)c1ccccc1[OH+]C(C)([O-])OC(C)=O","O=C(O)c1ccccc1[OH+]C(C)=O.[O-]C(C)=O")
        add("Proton transfer","Acetate","Acetate removes the extra proton to produce aspirin and acetic acid.",
            "O=C(O)c1ccccc1[OH+]C(C)=O.[O-]C(C)=O","O=C(O)c1ccccc1OC(C)=O.OC(C)=O")
    elif key=="named-85":
        add("Methyl transfer","Dimethylcadmium","A methyl group transfers from cadmium to the acyl carbon. A simplified O-bound intermediate tracks the metal.",
            "CC(=O)Cl.C[Cd]C","CC(Cl)(C)O[Cd]C")
        add("Acyl substitution","Tetrahedral intermediate","The carbonyl reforms. Chloride transfers to cadmium, leaving a ketone.",
            "CC(Cl)(C)O[Cd]C","CC(=O)C.Cl[Cd]C")
    elif key=="acid-reduction":
        add("Acid–base reaction","LiAlH₄","A hydride removes the acidic proton as hydrogen gas. Lithium is omitted and the aluminium species is simplified.",
            "CC(=O)O.[AlH4-]","CC(=O)[O-].[H][H].[AlH3]")
        add("Aluminium coordination","Aluminium hydride","The carboxylate binds aluminium. This helps make the oxygen group a better leaving group.",
            "CC(=O)[O-].[AlH3]","CC(=O)O[AlH3-]")
        add("First reduction","Aluminium hydride","Hydride addition and collapse release an aldehyde equivalent. The aluminium fragment is formal bookkeeping. The aldehyde is reduced further in situ.",
            "CC(=O)O[AlH3-]","CC=O.[O-][AlH2]")
        add("Further reduction","LiAlH₄","Hydride attacks the aldehyde carbon. The carbonyl oxygen becomes an alkoxide. Coordination is implicit.",
            "CC=O.[AlH4-]","CC[O-].[AlH3]")
        add("Protonate the alkoxide","Aqueous workup","Water donates a proton to the alkoxide oxygen, giving ethanol.","CC[O-].O","CCO.[OH-]")
    elif key=="named-76":
        add("Zinc oxidation","Zn","Zinc supplies two electrons. This half-reaction is shown separately for electron accounting.",
            "BrCCBr.[Zn]","BrCCBr.[Zn+2]",electrons=-2)
        add("Reductive elimination","Two electrons from zinc","Both bromines leave as bromide and the carbon–carbon π bond forms. The two half-reactions are coupled.",
            "BrCCBr.[Zn+2]","C=C.[Br-].[Br-].[Zn+2]",electrons=2)
    elif key=="named-29":
        add("Metal oxidation","Zn(Hg)","Zinc supplies four electrons overall per ketone. Two zinc atoms represent the metal surface. Mercury modifies that surface.",
            "CC(C)=O.[Zn].[Zn]","CC(C)=O.[Zn+2].[Zn+2]",electrons=-4)
        add("Carbonyl reduction · net change","HCl / Zn(Hg)","Acid supplies hydrogen. The carbonyl oxygen leaves as water and carbon gains two hydrogens. This half-reaction summarises surface events whose exact order is uncertain.",
            "CC(C)=O.[OH3+].[OH3+].[OH3+].[OH3+]","CCC.O.O.O.O.O",electrons=4)
    elif key=="named-33":
        add("One cleavage outcome · net oxidation","[O] in aqueous solution","An oxidant accepts six electrons in this formal half-reaction. Water balances oxygen and hydrogen. No specific oxidant or oxygen source is established. Other cleavages are possible.",
            "CCC(C)=O.O.O.O","CC(=O)[O-].CC(=O)[O-].[H+].[H+].[H+].[H+].[H+].[H+].[H+].[H+]",C=[0,1,3,2],O=[1,2,0,3],electrons=-6)
        add("Acidification","H⁺","The two acetate ions take up protons, giving ethanoic acid.","CC(=O)[O-].CC(=O)[O-].[H+].[H+]","CC(=O)O.CC(=O)O")
    elif key=="named-69":
        add("First oxidation equivalent","[O]","The oxidant accepts one electron as a phenolic proton is lost. A semiquinone radical represents the one-electron level. The actual sequence depends on the oxidant.",
            "Oc1ccc(O)cc1.O","[O]c1ccc(O)cc1.[OH3+]",electrons=-1)
        add("Second oxidation equivalent","[O]","Loss of the second proton and electron produces two carbonyl groups and reorganises the π bonds.",
            "[O]c1ccc(O)cc1.O","O=C1C=CC(=O)C=C1.[OH3+]",electrons=-1)
    elif key=="named-67":
        add("Hydrogen removal · surface model","Hot copper","Copper promotes loss of hydrogen from O–H and the neighbouring C–H bond. The Cu–H links represent surface-bound hydrogen.",
            "CCO.[Cu].[Cu]","CC=O.[CuH].[CuH]")
        add("Release hydrogen","Cu surface","Surface hydrogen combines as H₂, freeing the copper sites.","CC=O.[CuH].[CuH]","CC=O.[Cu].[Cu].[H][H]")
    elif key=="named-25":
        add("Hydrogen activation","H₂ / Pd on BaSO₄","Two palladium sites illustrate dissociation of H₂. The support moderates activity to limit further reduction.",
            "CC(=O)Cl.[H][H].[Pd].[Pd]","CC(=O)Cl.[PdH].[PdH]")
        add("Hydrogenolysis · net transfer","Supported palladium","Hydrogen replaces acyl chlorine. The other hydrogen leaves with chlorine as HCl. Surface intermediates are condensed.",
            "CC(=O)Cl.[PdH].[PdH]","CC=O.Cl.[Pd].[Pd]")
    elif key=="named-26":
        add("Benzylic oxidation · formal accounting","Chromyl chloride","Chromyl chloride oxidises the benzylic carbon. Two oxidant units are shown as electron acceptors. The coupled chromium complex and its ligands are simplified.",
            "Cc1ccccc1.O=[Cr](=O)(Cl)Cl.O=[Cr](=O)(Cl)Cl",
            "Cc1ccccc1.[O-][Cr]([O-])(Cl)Cl.[O-][Cr]([O-])(Cl)Cl",electrons=4)
        add("Aldehyde release · net half-reaction","Hydrolytic workup","Hydrolysis releases benzaldehyde from the complex. Water balances the organic half-reaction. This does not establish the oxygen source or a free aldehyde before workup.",
            "Cc1ccccc1.O","O=Cc1ccccc1.[H+].[H+].[H+].[H+]",electrons=-4)
    return stages
