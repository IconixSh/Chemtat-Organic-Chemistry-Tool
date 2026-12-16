"use client";
import MolecularStage from "./molecular-stage";
import {useState} from "react";

import {ModelBoard} from "./studio";

export default function PairView({models}){
  const [overlap,setOverlap]=useState(0),[zoom,setZoom]=useState(1),[resetKey,reset]=useState(0),[frame,twist]=useState(24);
  const {left,right,torsion}=models;
  const codes=g=>Object.values(g.sites??{}).filter(Boolean);
  const configuration=g=>codes(g).some(s=>s==="E"||s==="Z")?[...new Set(codes(g))].join(", "):codes(g).join(", ");
  const marked=Object.keys(left.sites??{}).length+Object.keys(right.sites??{}).length>0;
  return <figure><figcaption className="pairKey">
    {[left,right].map((g,i)=><strong key={i}>Molecule {i?"B":"A"} {torsion?(i?180-frame*5:180)+"°":configuration(g)}</strong>)}
  </figcaption>
    <div className="comparisonBoard"><ModelBoard zoom={zoom} setZoom={setZoom} onReset={()=>reset(v=>v+1)}>
      <MolecularStage geometry={left} comparison={right} positions={torsion?torsion[frame]:right.positions}
        overlap={overlap} zoom={zoom} resetKey={resetKey} className="pairScene" label="Paired ball-and-stick molecular models"/>
    </ModelBoard>
    <div className="comparisonTools"><label>Overlay models <input type="range" min="0" max="100" value={overlap} onChange={e=>setOverlap(+e.target.value)}/></label>
    <button onClick={()=>setOverlap(overlap?0:100)}>{overlap?"Separate models":"Align and overlay"}</button>
    {torsion&&<label>Butane dihedral angle · {180-frame*5}° <input type="range" min="0" max="24" value={frame} onChange={e=>twist(+e.target.value)}/></label>}
    </div></div>
    <p>{marked && <><b className="pairMarker">Gold rings</b> {torsion?"mark the carbon that rotates about the central bond.":codes(left).length?"mark the stereocentres or double bonds with different configurations.":"mark atoms outside the matched structure."} </>}{torsion?"Set B to 180° to match A.":"Drag to rotate both models together. Overlay to compare their positions."}</p></figure>;
}
