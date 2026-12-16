import test from "node:test";
import assert from "node:assert/strict";
import {hoveredCompound,bondFrame,chargeSigns,pairKey,reactionBonds} from "./app/reaction-bonds.mjs";

test("charge signs follow the reacting atoms and distinguish partial bonds",()=>{
  const sites={"leaving group":1,nucleophile:2};
  const initial=["C","Br","O-"];
  const signs=(labels,partial=[])=>chargeSigns([labels,[],[],partial],sites,initial);
  assert.deepEqual(signs(initial),["","","−"]);
  assert.deepEqual(signs(initial,[[0,1,.5],[2,0,.5]]),["","δ−","δ−"]);
  assert.deepEqual(signs(["C+","Br-","O-"]),["+","−","−"]);
  assert.deepEqual(signs(["C","Br-","O"]),["","−",""]);
  assert.deepEqual(signs(["C","Br-","N+"]),["","−","+"]);
});

test("a proton transfer moves the positive charge to the acceptor",()=>{
  const sites={nucleophile:0,"proton acceptor":2};
  const initial=["O","H","O"];
  const signs=(labels,partial=[])=>chargeSigns([labels,[],[],partial],sites,initial);
  assert.deepEqual(signs(["O+","H","O"]),["+","",""]);
  assert.deepEqual(signs(["O+","H","O"],[[0,1,.5],[2,1,.5]]),["δ+","","δ+"]);
  assert.deepEqual(signs(["O","H","O+"]),["","","+"]);
});

test("hover names follow the departing ion and transferred proton",()=>{
  const row={
    molecules:{offset:2,acceptorOffset:4,departing:[1],substrate:"CBr",reagent:"O",acid:"[OH3+]"},
    cameraAtoms:{"reaction center":0,"leaving group":1,target:0,nucleophile:2,
      "transferred proton":3,"proton acceptor":4},
    smiles:"C[OH2+]",afterProtonLoss:{smiles:"CO"},
    frames:[
      [["C","Br","O","H","O"],[],[[0,1],[2,3]],[]],
      [["C","Br-","O+","H","O"],[],[[0,2],[2,3]],[]],
      [["C","Br-","O","H","O+"],[],[[0,2],[4,3]],[]]
    ]
  };
  assert.equal(hoveredCompound(row,0,1).structure,"CBr");
  assert.equal(hoveredCompound(row,1,1).name,"Bromide ion");
  assert.equal(hoveredCompound(row,1,2).structure,row.smiles);
  assert.equal(hoveredCompound(row,2,2).structure,"CO");
  assert.equal(hoveredCompound(row,2,3).structure,"[OH3+]");
});

test("trajectory pairs retain their identity as sigma and pi overlaps change",()=>{
  const atoms=["C","C","Br","C","N","O-"];
  const positions=[[0,0,0],[1.5,0,0],[0,1.9,0],[3,0,0],[4.2,0,0],[2,3,0]];
  const retained=[[1,0],[1,3],[3,4]];
  const frame=(solid,partial,pi)=>[atoms,positions,[...retained,...solid],partial,[[1,5]],"",pi];
  const frames=[frame([[0,2]],[],[]),frame([],[[2,0,.4],[5,0,.6]],[[0,1,.6]]),
    frame([[0,5]],[],[[0,1,1]])];
  const catalog=reactionBonds({frames,multipleBonds:[[3,4,3]]});
  assert.deepEqual(catalog.changing.map(i=>catalog.entries[i].key).sort(),["0-1","0-2","0-5"]);
  const state=(a,b,t)=>bondFrame(catalog,frames[t]).strengths[catalog.indices.get(pairKey(a,b))];
  assert.equal(catalog.indices.has(pairKey(1,5)),false);
  assert.equal(catalog.bonds[catalog.indices.get("3-4")][2],3);
  assert.equal(catalog.symbols[5],"O");
  assert.deepEqual(frames.map((_,t)=>state(0,2,t).sigma),[1,.4,0]);
  assert.deepEqual(frames.map((_,t)=>state(0,5,t).sigma),[0,.6,1]);
  assert.deepEqual(frames.map((_,t)=>state(0,1,t)),[
    {sigma:1,pi:0},{sigma:1,pi:.6},{sigma:1,pi:1}
  ]);
});
