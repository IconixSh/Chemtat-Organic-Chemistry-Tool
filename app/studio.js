import {elementColor} from "./element-colors";
import {useState} from "react";

const icons={
  plus:"M10 5v10M5 10h10M17 17l5 5M18 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0",
  minus:"M5 10h10M17 17l5 5M18 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0",
  fit:"M3 9V3h6M15 3h6v6M3 15v6h6M15 21h6v-6M9 12h6M12 9v6",
  grid:"M3 3h18v18H3zM9 3v18M15 3v18M3 9h18M3 15h18",
  labels:"M3 7V4h18v3M12 4v16M8 20h8",
  layers:"M2 7l10-5 10 5-10 5zM2 12l10 5 10-5M2 17l10 5 10-5",
  panel:"M2 4h20v16H2zM14 4v16",
  cube:"M3 7l9-5 9 5v10l-9 5-9-5zM3 7l9 5 9-5M12 12v10",
  ring:"M3 7l9-5 9 5v10l-9 5-9-5zM7 9l5-3M17 9v6M7 15l5 3",
  prev:"M18 5 8 12l10 7zM5 5v14",
  next:"M6 5l10 7-10 7zM19 5v14",
  play:"M6 4l13 8-13 8z",
  pause:"M7 4v16M17 4v16"
};

export function Glyph({name}){
  return <svg aria-hidden="true" width="19" height="19" viewBox="0 0 24 24" fill={name==="play"?"currentColor":"none"}
    stroke="currentColor" strokeLinecap="round" strokeLinejoin="round" strokeWidth="1.7"><path d={icons[name]}/></svg>;
}

export function Tool({name,label,active,onClick,disabled}){
  return <button type="button" className="studioTool" title={label} aria-label={label} aria-pressed={active} onClick={onClick} disabled={disabled}><Glyph name={name}/></button>;
}

// Keep the toolbar outside the SVG so picking and dragging still use the
// model's own coordinate system, including when the view is magnified.
export function ModelBoard({children,onReset,zoom,setZoom}){
  const [grid,showGrid]=useState(false);
  const [labels,showLabels]=useState(true);
  const [localZoom,magnify]=useState(1);
  const value=zoom??localZoom;
  const change=setZoom??magnify;
  return <div className="modelBoard" data-grid={grid} data-labels={labels}>
    <div className="studioRail" role="group" aria-label="Canvas tools">
      <Tool name="plus" label="Zoom in" disabled={value>=3} onClick={()=>change(Math.min(3,value+.25))}/>
      <Tool name="minus" label="Zoom out" disabled={value<=.5} onClick={()=>change(Math.max(.5,value-.25))}/>
      <Tool name="fit" label="Reset 3D view" onClick={()=>{change(1);onReset();}}/>
      <span/>
      <Tool name="grid" label="Graph paper" active={grid} onClick={()=>showGrid(!grid)}/>
      <Tool name="labels" label="Atom symbols" active={labels} onClick={()=>showLabels(!labels)}/>
    </div>
    <div className="modelPaper" style={{"--magnification":zoom==null?value:1}}>{children}</div>
  </div>;
}

export function StudioRail({command,projection,layers,toggle}){
  return <div className="studioRail" role="group" aria-label="Canvas tools">
    <Tool name="plus" label="Zoom in" disabled={projection} onClick={()=>command.current?.(.8)}/>
    <Tool name="minus" label="Zoom out" disabled={projection} onClick={()=>command.current?.(1.25)}/>
    <Tool name="fit" label="Reset 3D view" disabled={projection} onClick={()=>command.current?.(0)}/>
    <span/>
    {[["grid","Graph paper"],["labels","Atom symbols"],["layers","Reaction halos"],["panel","Step inspector"]].map(([name,label])=>
      <Tool key={name} name={name} label={label} active={layers[name]} disabled={projection && name==="layers"} onClick={()=>toggle(name)}/>)}
  </div>;
}

export function ElementStrip({model,selected,highlight}){
  return <div className="elementStrip" role="group" aria-label="Highlight elements in this stage">
    <span>Elements</span>
    {[...new Set(model.symbols)].map(symbol=>{
      const atoms=model.symbols.flatMap((s,i)=>s===symbol?[i]:[]);
      return <button key={symbol} title={"Highlight "+symbol} aria-pressed={selected?.element===symbol}
        onClick={()=>highlight({term:symbol,element:symbol,atoms})}>
        <i style={{background:elementColor(symbol)}}/>{symbol}</button>;
    })}
  </div>;
}
