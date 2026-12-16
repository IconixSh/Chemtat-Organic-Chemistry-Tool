import * as THREE from "three";
import {elementColor} from "./element-colors";

// Pick a single view for both endpoints. Avoid hiding the reaction site behind
// another molecule while keeping the camera still during the animation.
export function initialView(model){
  const points=[model.start,model.end].map(frame=>frame.map((p,i)=>p && new THREE.Vector3(...p)));
  const axes=[new THREE.Vector3(.3,.18,1).normalize()];
  for(let j=0;j<16;j++){
    const y=(j+.5)/8-1,r=Math.sqrt(1-y*y);
    axes.push(new THREE.Vector3(r*Math.cos(j*2.4),y,r*Math.sin(j*2.4)));
  }
  let best=axes[0],minimum=Infinity;
  for(const axis of axes){
    const right=new THREE.Vector3().crossVectors(new THREE.Vector3(0,1,0),axis).normalize();
    const up=new THREE.Vector3().crossVectors(axis,right);
    let score=0;
    for(const frame of points){
      const projected=frame.map(p=>p && [p.dot(right),p.dot(up)]).filter(Boolean);
      for(let i=0;i<projected.length;i++){
        const [x,y]=projected[i];
        for(let j=0;j<i;j++){
          const dx=x-projected[j][0],dy=y-projected[j][1];
          score+=Math.max(0,1-dx*dx-dy*dy)**2;
        }
      }
    }
    if(score<minimum){minimum=score;best=axis;}
  }
  return best;
}


export function fitMolecule(camera,center,endpoints){
      const inverse=camera.quaternion.clone().invert();
      const slope=Math.tan(THREE.MathUtils.degToRad(camera.fov/2))*.93;
      let fitDistance=3;
      for(const point of endpoints){
        const {x,y,z}=point.clone().sub(center).applyQuaternion(inverse);
        const extent=Math.max((Math.abs(x)+.6)/camera.aspect,Math.abs(y)+.6);
        fitDistance=Math.max(fitDistance,z+.6+extent/slope);
      }
      return fitDistance;
}

export function molecularKit(scene,{lighting=true,software=false}={}){
  if(lighting){
    scene.add(new THREE.HemisphereLight(0xffffff,0x84938e,2));
    const light=new THREE.DirectionalLight(0xffffff,2);
    light.position.set(3,7,5);scene.add(light);
  }
  const ball=new THREE.SphereGeometry(1,software?10:20,software?8:16);
  const stick=new THREE.CylinderGeometry(1,1,1,10);
  const materials=new Set();
  function mesh(shape,color){
    const material=new THREE.MeshStandardMaterial({color});
    materials.add(material);
    const obj=new THREE.Mesh(shape,material);
    scene.add(obj);return obj;
  }
  function atom(symbol){
    const obj=mesh(ball,elementColor(symbol));
    obj.scale.setScalar(atomRadius(symbol));return obj;
  }
  function dispose(){
    ball.dispose();stick.dispose();
    for(const m of materials)m.dispose();
  }
  return {ball,stick,mesh,atom,dispose};
}

export const atomRadius=symbol=>symbol==="H"?.19:.34;
const up=new THREE.Vector3(0,1,0);
export function placeStick(mesh,p,q,weight=1,shift=0){
  const direction=q.clone().sub(p);
  const length=direction.length();
  direction.normalize();
  mesh.visible=weight>.005 && length>0;
  mesh.position.copy(p).lerp(q,.5);
  if(shift){
    const offset=new THREE.Vector3(Math.abs(direction.y)>.9?1:0,Math.abs(direction.y)>.9?0:1,0);
    mesh.position.addScaledVector(offset.cross(direction).normalize(),shift);
  }
  mesh.scale.set(.05*weight,length,.05*weight);
  mesh.quaternion.setFromUnitVectors(up,direction);
}

export function atomTags(container,symbols){
  return symbols.map((symbol,i)=>{
    const tag=document.createElement("span");
    tag.className="routeElementLabel";tag.textContent=symbol;tag.dataset.atom=i;
    if(symbol==="H")tag.classList.add("hydrogen");
    container.appendChild(tag);
    return tag;
  });
}

export function projectTags(atoms,camera,tags,w,h){
  const points=atoms.map(atom=>{
    if(!atom.visible || atom.scale.x<.05)return null;
    const p=atom.position.clone().project(camera);
    const edge=atom.position.clone().addScaledVector(new THREE.Vector3().setFromMatrixColumn(camera.matrixWorld,0),atom.scale.x*1.32).project(camera);
    return {x:(1+p.x)*w/2,y:(1-p.y)*h/2,r:Math.max(4,Math.abs(edge.x-p.x)*w/2),z:p.z};
  });

  const nearer=[];
  for(const [i,p] of points.map((p,i)=>[i,p]).sort((a,b)=>(a[1]?.z??2)-(b[1]?.z??2))){
    const tag=tags[i];tag.hidden=true;
    if(!p || Math.abs(p.z)>1)continue;
    const covered=nearer.some(n=>Math.hypot(p.x-n.x,p.y-n.y)<n.r);
    nearer.push(p);
    if(covered || p.x<0 || p.y<0 || p.x>w || p.y>h)continue;
    tag.hidden=false;tag.style.left=p.x+"px";tag.style.top=p.y+"px";
    tag.style.fontSize=Math.min(13,Math.max(8,p.r*1.2))+"px";
  }
  return points;
}

// OrbitControls computes perspective pan distances at unit camera zoom.
export function setDragMode(controls,pan,zoom=1){
  controls.mouseButtons.LEFT=pan?THREE.MOUSE.PAN:THREE.MOUSE.ROTATE;
  controls.touches.ONE=pan?THREE.TOUCH.PAN:THREE.TOUCH.ROTATE;
  controls.panSpeed=1/zoom;
}
