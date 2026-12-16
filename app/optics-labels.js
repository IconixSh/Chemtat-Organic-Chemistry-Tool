import {Scene} from "three";
import {CSS3DObject,CSS3DRenderer} from "three/addons/renderers/CSS3DRenderer.js";

// Each plaque occupies a fixed span along the bench, in world units.
const plaques=[
  [-5.08,1.42,"Light source"],
  [-3.84,.92,"Light beam"],
  [-2.6,1.42,"Polarizer"],
  [0,2.85,"Sample cell","Sample molecule"],
  [1.97,.9,"Bench rail"],
  [3.28,1.58,"Analyzer","Analyzer axis"],
  [5,1.55,"Screen"]
];

export function benchSigns(host,top,onPart){
  // The same perspective camera projects the lettering for WebGL and SVG.
  const layer=new CSS3DRenderer();
  const sheet=new Scene();
  const root=layer.domElement;
  root.className="benchSigns";
  const buttons=[];
  host.appendChild(root);
  for(const [x,width,title,detail] of plaques){
    const plate=document.createElement("div");
    plate.className="benchSign";
    plate.style.width=width*100+"px";
    for(const name of [title,detail].filter(Boolean)){
      const button=document.createElement("button");
      button.type="button";
      button.textContent=name;
      button.setAttribute("aria-controls","bench-definition");
      button.onclick=()=>onPart(name);
      buttons.push(button);
      plate.appendChild(button);
    }
    const sign=new CSS3DObject(plate);
    plate.style.pointerEvents="none";
    sign.scale.setScalar(.01);
    sign.position.set(x,top,1.33);
    sign.rotation.x=-Math.PI/2;
    sheet.add(sign);
  }
  return {
    select(name){
      for(const button of buttons)button.setAttribute("aria-pressed",String(button.textContent===name));
    },
    resize:(width,height)=>layer.setSize(width,height),
    render(camera,close){
      root.hidden=close || camera.position.y<=top;
      if(root.hidden)return;
      // Use the near edge of the rail and turn the lettering for rear views.
      const rear=camera.position.z<0;
      for(const sign of sheet.children){
        sign.position.z=rear?-1.33:1.33;
        sign.rotation.z=rear?Math.PI:0;
      }
      layer.render(sheet,camera);
    },
    dispose:()=>root.remove()
  };
}
