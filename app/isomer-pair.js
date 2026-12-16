"use client";
import MolecularStage from "./molecular-stage";
import {useState} from "react";

import {ModelBoard} from "./studio";

export default function PairView({models}){
  const [overlap,setOverlap]=useState(0),[zoom,setZoom]=useState(1),[resetKey,reset]=useState(0),[frame,twist]=useState(24);
  const [aligned,align]=useState(false);
  const {left,right,torsion,initial}=models;
  return <figure><figcaption>3D comparison · A in teal, B in rust. Drag to rotate. Select Pan view or hold Shift and drag to move across the models.</figcaption>
    <div className="comparisonBoard"><ModelBoard zoom={zoom} setZoom={setZoom} onReset={()=>reset(v=>v+1)}>
      <MolecularStage geometry={left} comparison={right} positions={torsion?torsion[frame]:aligned?right.positions:initial}
        overlap={overlap} zoom={zoom} resetKey={resetKey} className="pairScene" label="Paired ball-and-stick molecular models"/>
    </ModelBoard>
    <div className="comparisonTools"><label>Overlay models <input type="range" min="0" max="100" value={overlap} onChange={e=>{setOverlap(+e.target.value);align(true);}}/></label>
    <button onClick={()=>{align(!overlap);setOverlap(overlap?0:100);}}>{overlap?"Separate models":"Align and overlay"}</button>
    {torsion&&<label>Butane dihedral angle · {180-frame*5}° <input type="range" min="0" max="24" value={frame} onChange={e=>twist(+e.target.value)}/></label>}
    </div></div>
    <p>{torsion?"Overlay the models and rotate B to 180° to match A.":"Overlay uses rotation and translation. Rotate the view to inspect atoms that still point in different directions."}</p></figure>;
}
