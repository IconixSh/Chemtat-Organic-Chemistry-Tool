// Resolve whole chemical names and formulas against the current scene only.
// Use the original case for short symbols (CO and Co denote different species).
function key(term){
  return term.length<=2 ? term : term.toLowerCase();
}

export function referenceIndex(targets){
  const terms=new Map();
  for(const target of targets){
    for(const term of target.terms.filter(Boolean)){
      terms.set(key(term),{...target,term});
    }
  }
  const escaped=[...terms.values()].map(t=>t.term).sort((a,b)=>b.length-a.length)
    .map(term=>term.replace(/[.*+?^$\x7b\x7d()|[\]\\]/g,"\\$&"));
  const pattern=escaped.length ? new RegExp("(?<![\\p{L}\\p{N}])("+escaped.join("|")+")(?![\\p{L}\\p{N}])","giu") : null;
  return {get:term=>terms.get(key(term)),pattern};
}

export function ChemicalLink({target,selected,onSelect,children}){
  if(!target)return children;
  return <button type="button" className="chemicalReference" aria-pressed={selected===target.atoms}
    title={target.caption??"Highlight in the molecular view"} onClick={()=>onSelect(target)}>
    {children}
  </button>;
}

export function chemicalText(text,index,selected,onSelect){
  if(!text || !index.pattern)return text;
  return text.split(index.pattern).map((part,i)=>i%2?
    <ChemicalLink key={i} target={index.get(part)} selected={selected} onSelect={onSelect}>{part}</ChemicalLink>:part);
}

export function sceneReferences(model,roles){
  // Identical molecules can appear more than once, e.g. two ether ligands.
  const groups=new Map();
  for(const p of model.participants??[]){
    const id=p.structure??p.label;
    const group=groups.get(id)??{atoms:[],terms:[]};
    group.atoms.push(...p.atoms);
    group.terms.push(p.label,p.label?.split(" · ")[0],...(p.terms??[]));
    groups.set(id,group);
  }
  const targets=[...groups.values()];
  for(const note of model.annotations??[]){
    targets.push({terms:[note.label,note.label.split(" · ")[0]],atoms:note.atoms??[note.atom],endpoint:note.endpoint});
  }
  targets.push(...(model.textTargets??[]));
  const known=referenceIndex(targets);
  for(const role of roles??[]){
    const match=known.get(role.name)??known.get(role.formula);
    targets.push({...match,terms:[role.name,role.formula],atoms:match?.atoms??[],
      caption:match?.caption??(match?undefined:role.name+" is a reaction condition without a separate atom model in this stage.")});
  }
  return referenceIndex(targets);
}
