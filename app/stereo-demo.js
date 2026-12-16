"use client";
import {useEffect, useRef, useState} from "react";
import {createOpticsScene} from "./optics-scene";
import {samples,sampleAngle,signedAngle,pathDm,concentration,transmissionAmplitude} from "./polarimetry.mjs";
import dynamic from "next/dynamic";
import {Tool,ViewerTools} from "./studio";
const BondInspector=dynamic(()=>import("./bond-inspector"),{ssr:false});

const definitions={
  "Light source":"The lamp produces the light used for the measurement. This model uses the sodium D line because the rotation of a sample depends on the wavelength of light.",
  "Light beam":"The light travelling along the bench. The gold wave shows the direction in which the electric field vibrates after the polarizer.",
  "Polarizer":"A filter that lets through the component of light vibrating along one direction. This gives the light a known plane of polarization before it enters the sample.",
  "Sample cell":"A transparent tube that holds the solution. Its length sets how far light travels through the sample. Doubling that distance doubles the rotation for the same solution.",
  "Sample molecule":"A model of a chiral molecule in the solution. The combined effect of many molecules rotates the plane of polarization. The direction and size of this rotation are measured experimentally.",
  "Bench rail":"The support that keeps the source, filters, sample cell and screen lined up so the beam passes through each one.",
  "Analyzer":"A second polarizing filter that you can rotate. Turning it changes how much light reaches the screen and helps you measure how far the sample rotated the polarization.",
  "Analyzer axis":"The direction of vibration the analyzer transmits, marked in teal. The screen is brightest when this axis lines up with the incoming polarization and darkest when they are perpendicular.",
  "Screen":"The surface where you see the light that passes through the analyzer. Its brightness shows how much of the beam gets through."
};

function AnalyzerDial({angle,rotation}){
  return <figure className="analyzerDial">
    <svg viewBox="-52 -52 104 104" role="img" aria-label={`Detector view. Analyzer ${signedAngle(angle)}, incoming polarization ${signedAngle(rotation)}`}>
      <circle r="47" fill="var(--scene)" stroke="var(--rule)"/>
      {Array.from({length:24},(_,i)=><line key={i} y1="-43" y2={i%6===0?-35:-39} stroke="#bdcbc5" transform={`rotate(${15*i})`}/>)}
      <line y1="-40" y2="40" stroke="#aab6b1" strokeDasharray="2 3"/>
      <line y1="-36" y2="36" stroke="#ffce72" strokeWidth="5" transform={`rotate(${rotation})`}/>
      <line y1="-41" y2="41" stroke="#77dacf" strokeWidth="2" transform={`rotate(${angle})`}/>
    </svg>
    <figcaption><b>Detector view</b><span className="angleAnalyzer">Analyzer {signedAngle(angle)}</span>
      <span className="angleLight">Light {signedAngle(rotation)}</span><small>Vertical is 0°. Clockwise is positive.</small></figcaption>
  </figure>;
}

export default function StereoDemo() {
  const host=useRef(null), scene=useRef(null);
  const [id,setId]=useState("neomenthol"), [angle,setAngle]=useState(0);
  const sample=samples[id], rotation=sampleAngle(id);
  const [close,setClose]=useState(false), [playing,setPlaying]=useState(false);
  const [inspection,inspect]=useState(null);
  const [part,selectPart]=useState(null);
  const definition=useRef(null);
  useEffect(()=>{
    scene.current=createOpticsScene(host.current,inspect,selectPart);
    setPlaying(!window.matchMedia("(prefers-reduced-motion: reduce)").matches);
    return ()=>{scene.current.dispose();scene.current=null;};
  },[]);
  useEffect(()=>{
    scene.current.selectPart(part);
    if(part)definition.current.scrollIntoView({block:"nearest"});
  },[part]);
  useEffect(()=>scene.current.sample(id),[id]);
  useEffect(()=>scene.current.analyzer(angle),[angle]);
  useEffect(()=>scene.current.focus(close),[close]);
  useEffect(()=>scene.current.play(playing),[playing]);
  const intensity=100*transmissionAmplitude(angle,rotation)**2;
  const extinction=Number((rotation+(rotation>0?-90:90)).toFixed(2));
  return <section className="opticsLab" aria-label="Menthol and neomenthol polarimetry demo">
    <div className="opticsStage">
      <h2>{sample.name} in polarized light</h2>
      <div className="opticalBoard"><div className="opticsViewport">
        <div ref={host} className="opticsScene" role={close?"img":"group"} aria-label={close?
          "Rotatable ball-and-stick model of "+sample.name:
          "Optical bench. The light beam travels from the source through the polarizer, sample cell and rotating analyzer to the screen. Labels identify the sample molecule, analyzer transmission axis and bench rail."}/>
        <ViewerTools className="opticsZoom">
          <Tool name="plus" label="Zoom in" onClick={()=>scene.current.zoom(.8)}/>
          <Tool name="minus" label="Zoom out" onClick={()=>scene.current.zoom(1.25)}/>
        </ViewerTools>
      </div>
      <div className="opticsActions">
        <button onClick={()=>{selectPart(null);setClose(!close);}}>{close?"Return to optical bench":"Inspect molecule"}</button>
        {close && <button onClick={()=>inspect({index:0,geometry:scene.current.geometry()})}>Inspect bond orbitals</button>}
        {!close && <button onClick={()=>setPlaying(!playing)}>{playing?"Pause light":"Play light"}</button>}
        <small>{!close && "Select a label for its definition · "}Drag to orbit · Scroll or pinch to zoom</small>
      </div>
      </div>
      {!close && <AnalyzerDial angle={angle} rotation={rotation}/>}
      <p className="opticsLegend">{close?
        "Carbon is slate, oxygen is red and hydrogen is ivory. Click a bond to inspect its σ overlap.":
        "The gold wave turns inside the sample cell. The teal bar marks the analyzer’s transmission axis."}</p>
      {inspection && <BondInspector geometry={inspection.geometry} initialBond={inspection.index} onClose={()=>inspect(null)}/>}
    </div>
    <div className="opticsControls">
      <aside id="bench-definition" ref={definition} aria-live="polite" hidden={!part}>
        {part && <><button type="button" aria-label="Close definition" onClick={()=>selectPart(null)}>×</button>
          <h3>{part}</h3><p>{definitions[part]}</p></>}
      </aside>
      <fieldset><legend>Sample in ethanol</legend>
        <div className="opticsActions">{Object.entries(samples).map(([key,s])=><button key={key} aria-pressed={id===key}
          onClick={()=>{
            setId(key);
            setAngle(sampleAngle(key));
          }}>{s.name}</button>)}</div>
        <p>The hydroxyl and isopropyl groups are <strong>{sample.relative}</strong> in {sample.name}. These two diastereomers differ at the hydroxyl-bearing carbon. Their rotation directions come from experiment.</p>
        <p>At the sodium D line, the reported specific rotation in ethanol is <b>{signedAngle(sample.specific)}</b>. For a {pathDm} dm cell and {concentration.toFixed(2)} g/mL solution, the modeled rotation is <b>{signedAngle(rotation)}</b>.</p>
      </fieldset>
      <label htmlFor="analyzerAngle">Analyzer angle <output>{signedAngle(angle)}</output></label>
      <input id="analyzerAngle" type="range" min="-90" max="90" step=".05" value={angle} onChange={e=>setAngle(Number(e.target.value))}/>
      <div className="opticsActions"><button onClick={()=>setAngle(rotation)}>Align for maximum</button>
        <button onClick={()=>setAngle(extinction)}>Cross for extinction</button></div>
      <div className="opticsReading"><span>Relative screen intensity</span><output>{Number(intensity.toFixed(2))}%</output></div>
      <details><summary>How would you measure optical rotation?</summary>
        <p>Find the darkest screen with a solvent blank. Insert the sample and turn the analyzer to find extinction again. The change in angle gives the sample’s rotation relative to the blank.</p>
        <p>Only a measurement establishes the observed rotation of a real sample. Record wavelength, temperature, solvent, concentration and cell length. A cis or trans label alone cannot give the sign or magnitude of a chiral sample’s rotation.</p>
        <p><a href="https://www.leffingwell.com/download/cooling_agents.pdf#page=3">Specific rotations in ethanol, Figure 1</a> · <a href="https://goldbook.iupac.org/terms/view/O04303">IUPAC definition of optical activity</a></p>
      </details>
    </div>
  </section>;
}
