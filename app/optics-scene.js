import {elementColors} from "./element-colors";
import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { SVGRenderer } from "three/addons/renderers/SVGRenderer.js";

import structures from "./menthol-geometry.json";
import {sampleAngle,transmissionAmplitude} from "./polarimetry.mjs";
import {createBenchLabels} from "./optics-labels";

const V = (x,y,z) => new THREE.Vector3(x,y,z);
const beamColor = 0xffce72;
const rad = Math.PI/180;

function bond(group, start, end, material, radius=.075) {
  const direction = end.clone().sub(start);
  const mesh = new THREE.Mesh(new THREE.CylinderGeometry(radius,radius,direction.length(),12),material);
  mesh.position.copy(start).lerp(end,.5);
  mesh.quaternion.setFromUnitVectors(V(0,1,0),direction.normalize());
  group.add(mesh);
  return mesh;
}

// The two MMFF-relaxed chair models share atom indices. Only the
// configuration at the hydroxyl-bearing carbon changes between samples.
function mentholModel(){
  const molecule=new THREE.Group();
  const {symbols,bonds}=structures;
  const sphere=new THREE.SphereGeometry(1,16,12);
  const sticks=new THREE.CylinderGeometry(.065,.065,1,10);
  const stick=new THREE.MeshPhongMaterial({color:0xa9b2ac});
  const materials=Object.fromEntries(Object.entries(elementColors).map(([key,color])=>[key,new THREE.MeshPhongMaterial({color})]));
  const atoms=symbols.map(symbol=>{
    const atom=new THREE.Mesh(sphere,materials[symbol]);
    atom.scale.setScalar(symbol==="H"?.22:.34);molecule.add(atom);return atom;
  });
  const links=bonds.map((_,i)=>{
    const mesh=new THREE.Mesh(sticks,stick);
    mesh.userData.bond=i;molecule.add(mesh);return mesh;
  });
  let positions;
  function select(id){
    positions=structures[id];
    atoms.forEach((atom,i)=>atom.position.fromArray(positions[i]));
    bonds.forEach(([a,b],i)=>{
      const start=atoms[a].position,end=atoms[b].position,axis=end.clone().sub(start);
      links[i].position.copy(start).lerp(end,.5);links[i].scale.y=axis.length();
      links[i].quaternion.setFromUnitVectors(V(0,1,0),axis.normalize());
    });
  }
  select("neomenthol");
  return {molecule,select,geometry:()=>({symbols,bonds,positions,hybridization:symbols.map(s=>s==="H"?null:"SP3")})};
}

export function createOpticsScene(host,onBond) {
  let renderer;
  try {
    renderer=new THREE.WebGLRenderer({antialias:true});
    renderer.setPixelRatio(Math.min(devicePixelRatio,2));
  } catch { renderer=new SVGRenderer(); }
  host.appendChild(renderer.domElement);
  const scene=new THREE.Scene(), camera=new THREE.PerspectiveCamera(35,1,.025,120);
  scene.background=new THREE.Color(getComputedStyle(host).getPropertyValue("--scene").trim());
  scene.add(new THREE.HemisphereLight(0xfff8e8,0x87a8b4,2.1));
  const key=new THREE.DirectionalLight(0xffefd3,2.3);
  key.position.set(-3,6,4); scene.add(key);
  const orbit=new OrbitControls(camera,renderer.domElement);
  orbit.enablePan=false; orbit.minDistance=.6; orbit.maxDistance=45;
  const bench=new THREE.Group();
  scene.add(bench);
  const hardware=new THREE.MeshPhongMaterial({color:0x849a97});
  const base=new THREE.MeshPhongMaterial({color:0x405657});
  const glow=new THREE.MeshBasicMaterial({color:beamColor});
  function box(x,y,z,sx,sy,sz,material) {
    const mesh=new THREE.Mesh(new THREE.BoxGeometry(sx,sy,sz),material);
    mesh.position.set(x,y,z); bench.add(mesh); return mesh;
  }
  function ring(x,r,group=bench) {
    const mesh=new THREE.Mesh(new THREE.TorusGeometry(r,.052,8,48),hardware);
    mesh.rotation.y=Math.PI/2; mesh.position.x=x; group.add(mesh);
  }
  function filter(x) {
    const group=new THREE.Group();
    group.position.x=x; bench.add(group); ring(0,.85,group);
    for(let i=-3;i<=3;i++){
      const z=i*.22, y=Math.sqrt(.83**2-z**2);
      bond(group,V(0,-y,z),V(0,y,z),hardware,.025);
    }
    return group;
  }
  const rail=box(0,-1.25,0,11.8,.18,1.45,base);
  for(const x of [-5,-3,-1,1,3,5]) box(x,-.94,0,.13,.61,.15,hardware);
  const lamp=box(-5.16,0,0,.62,.98,1.06,base);
  box(-4.82,0,0,.06,.52,.55,glow);
  const polarizer=filter(-3);
  const analyzer=filter(3);
  const axisMark=new THREE.MeshBasicMaterial({color:0x77dacf});
  bond(analyzer,V(.08,-.98,0),V(.08,.98,0),axisMark,.046);
  for(let i=0;i<12;i++){
    const t=i*Math.PI/6;
    bond(bench,V(3,.99*Math.cos(t),.99*Math.sin(t)),V(3,1.08*Math.cos(t),1.08*Math.sin(t)),hardware,.018);
  }
  for (const x of [-1.18,1.18]) ring(x,.7);
  const cell=new THREE.Mesh(new THREE.CylinderGeometry(.69,.69,2.36,40,1,true),
    new THREE.MeshBasicMaterial({color:0x9ddddd,transparent:true,opacity:.15,depthWrite:false,side:THREE.DoubleSide}));
  cell.rotation.z=Math.PI/2; bench.add(cell);
  const screen=box(5,0,0,.12,2.05,1.96,new THREE.MeshPhongMaterial({color:0xb4beb8}));
  const spotMaterial=new THREE.MeshBasicMaterial({color:beamColor,transparent:true,depthWrite:false});
  const spot=new THREE.Mesh(new THREE.CircleGeometry(.44,36),spotMaterial);
  spot.rotation.y=-Math.PI/2; spot.position.x=4.925; bench.add(spot);

  // Sample fixed transverse directions before the polarizer, then draw the
  // transmitted electric field along each filter's axis. Distances are schematic.
  const waves=[];
  function wave(x0,x1,beforeFilter,afterAnalyzer,orientation=0) {
    const count=96;
    const vertices=new THREE.Float32BufferAttribute(new Float32Array(count*3),3);
    const geometry=new THREE.BufferGeometry().setAttribute("position",vertices);
    const line=new THREE.Line(geometry,new THREE.LineBasicMaterial({color:beamColor,transparent:true,opacity:beforeFilter?.62:1}));
    line.frustumCulled=false; bench.add(line);
    waves.push({line,vertices,x0,x1,beforeFilter,afterAnalyzer,orientation});
  }
  for(const angle of [0,55,112]) wave(-4.78,-3,true,false,angle*rad);
  wave(-3,3,false,false); wave(3,4.92,false,true);

  const {molecule,select,geometry}=mentholModel();
  molecule.scale.setScalar(.16); scene.add(molecule);
  const labels=createBenchLabels(host,[
    {name:"Light source",object:lamp,anchor:V(0,.49,0),top:true},
    {name:"Polarizer",object:polarizer,anchor:V(0,.85,0),top:true},
    {name:"Sample cell",object:bench,anchor:V(-.85,.67,0),top:true},
    {name:"Analyzer",object:bench,anchor:V(3,1.08,0),top:true},
    {name:"Screen",object:screen,anchor:V(0,1,0),top:true},
    {name:"Light beam",object:bench,anchor:V(-4,0,0),top:false},
    {name:"Sample molecule",object:molecule,anchor:V(0,0,0),top:false},
    {name:"Analyzer axis",object:analyzer,anchor:V(.08,-.92,0),top:false},
    {name:"Bench rail",object:rail,anchor:V(4.1,0,.72),top:false}
  ]);
  let angle=0, rotation=sampleAngle("neomenthol"), close=false, running=false, phase=0, frame=0, previous=0;
  const surface=renderer.domElement;
  let press=null;
  function down(event){
    press=close && event.isPrimary && event.button===0 ? [event.clientX,event.clientY] : null;
  }
  function move(event){
    if(press && Math.hypot(event.clientX-press[0],event.clientY-press[1])>4)press=null;
  }
  function release(event){
    move(event);
    if(!press)return;
    press=null;
    const rect=surface.getBoundingClientRect();
    const cursor=new THREE.Vector2(2*(event.clientX-rect.left)/rect.width-1,1-2*(event.clientY-rect.top)/rect.height);
    const ray=new THREE.Raycaster();ray.setFromCamera(cursor,camera);
    const [hit]=ray.intersectObject(molecule,true);
    const index=hit?.object.userData.bond;
    if(index!==undefined)onBond({index,geometry:geometry()});
  }
  surface.addEventListener("pointerdown",down);surface.addEventListener("pointermove",move);
  surface.addEventListener("pointerup",release);
  const render=()=>renderer.render(scene,camera);
  function cameraChanged(){render();labels.update(camera);}
  orbit.addEventListener("change",cameraChanged);
  function drawLight() {
    const amplitude=transmissionAmplitude(angle,rotation);
    analyzer.rotation.x=-angle*rad;
    spotMaterial.opacity=amplitude**2;
    for(const {line,vertices,x0,x1,beforeFilter,afterAnalyzer,orientation} of waves){

      line.visible=!afterAnalyzer || Math.abs(amplitude)>1e-6;
      for(let i=0;i<vertices.count;i++){
        const x=x0+(x1-x0)*i/(vertices.count-1);
        // From the detector, looking toward the source, +y is up and -z
        // is right. Positive optical rotation is clockwise in that view.
        const fraction=THREE.MathUtils.clamp((x+1.18)/2.36,0,1);
        const tilt=beforeFilter?orientation:-(afterAnalyzer?angle:rotation*fraction)*rad;
        const value=.31*(afterAnalyzer?amplitude:1)*Math.sin(6*x-phase+(beforeFilter?orientation*2:0));
        vertices.setXYZ(i,x,value*Math.cos(tilt),value*Math.sin(tilt));
      }
      vertices.needsUpdate=true;
    }
    render();
  }
  function tick(time) {
    if(previous) phase+=(time-previous)*.003;
    previous=time; drawLight(); frame=requestAnimationFrame(tick);
  }
  function playback() {
    cancelAnimationFrame(frame); previous=0;
    if(running && !close) frame=requestAnimationFrame(tick);
  }
  function fit() {
    orbit.target.set(0,0,0);
    const distance=(close?2.3:12.8)/Math.min(1.35,camera.aspect);
    camera.position.copy(close?V(.15,.13,1):V(-.34,.32,1)).normalize().multiplyScalar(distance*1.66);
    orbit.update(); cameraChanged();
  }
  const resize=new ResizeObserver(()=>{
    const {width,height}=host.getBoundingClientRect();
    if(!width||!height)return;
    camera.aspect=width/height; camera.updateProjectionMatrix();
    renderer.setSize(width,height); fit();
  });
  resize.observe(host);
  return {
    geometry,
    sample(id){select(id);rotation=sampleAngle(id);drawLight();},
    analyzer(value){angle=value;drawLight();labels.update(camera);},
    focus(value){
      close=value;bench.visible=!close;labels.show(!close);
      scene.background.set(getComputedStyle(host).getPropertyValue(close?"--model-bg":"--scene").trim());
      fit();playback();
    },
    play(value){running=value;playback();},
    zoom(factor){
      const offset=camera.position.clone().sub(orbit.target);
      const distance=THREE.MathUtils.clamp(offset.length()*factor,orbit.minDistance,orbit.maxDistance);
      camera.position.copy(orbit.target).add(offset.normalize().multiplyScalar(distance));orbit.update();render();
    },
    dispose(){
      surface.removeEventListener("pointerdown",down);surface.removeEventListener("pointermove",move);
      surface.removeEventListener("pointerup",release);
      cancelAnimationFrame(frame);resize.disconnect();orbit.removeEventListener("change",cameraChanged);orbit.dispose();labels.dispose();
      const materials=new Set(), geometries=new Set();
      scene.traverse(obj=>{if(obj.geometry)geometries.add(obj.geometry);if(obj.material)materials.add(obj.material);});
      geometries.forEach(g=>g.dispose());materials.forEach(m=>m.dispose());
      renderer.dispose?.();renderer.domElement.remove();
    }
  };
}
