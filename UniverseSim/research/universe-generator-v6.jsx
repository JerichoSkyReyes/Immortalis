import { useState, useRef, useEffect, useCallback, useMemo } from "react";

// ═══════════════════════════════════════════════════════════════
// OBSERVABLE UNIVERSE GENERATOR — Project Immortalis v6 (+ Longevity Lab)
// Every seed produces a DIFFERENT universe: its own physical
// constants, its own chemistry, its own particle interaction
// rules, and its own emergent structures. Deterministic — the
// same seed always regenerates the same universe exactly, so a
// universe can be shared as a short code.
//
// This is procedural generation in the tradition of Lenia
// (Chan 2019), Conway's Life, and Ulam-von Neumann CA. It is a
// toy cosmos with invented physics, NOT a physics simulation.
// ═══════════════════════════════════════════════════════════════

// ── Deterministic PRNG (mulberry32) — same seed, same universe ──
function mulberry32(a){ return function(){ a|=0; a=a+0x6D2B79F5|0; let t=Math.imul(a^a>>>15,1|a); t=t+Math.imul(t^t>>>7,61|t)^t; return ((t^t>>>14)>>>0)/4294967296; }; }
function hashString(str){ let h=1779033703^str.length; for(let i=0;i<str.length;i++){ h=Math.imul(h^str.charCodeAt(i),3432918353); h=h<<13|h>>>19; } return (h>>>0); }
// readable seed words so a universe has a NAME, not just a number
const W1=["Vel","Quor","Ish","Tann","Mek","Oss","Ryn","Zeph","Ald","Bryn","Cael","Dorn","Eph","Fane","Gil","Hux","Ith","Jor","Kez","Lum","Nyx","Orr","Pax","Quil","Sev","Thal","Umbr","Vash","Wren","Xan","Yrr","Zhe"];
const W2=["ara","oth","ix","une","ael","orr","ys","ein","ura","ath","ol","eska","ian","ove","ynn","ash","ero","ume","ist","ann"];
function seedToName(seed){ const a=W1[seed%W1.length], b=W2[(seed>>>5)%W2.length]; const n=(seed>>>11)%900+100; return `${a}${b}-${n}`; }
function randomSeedName(){ const s=(Math.random()*4294967295)>>>0; return seedToName(s); }

// ═══ UNIVERSE GENESIS ═══════════════════════════════════════════
// From a seed, derive an entire self-consistent set of laws.
const ELEM_GLYPH=["◦","•","◆","▲","■","✦","✜","❋","⬢","◈","✧","⬟"];

function generateUniverse(seedStr){
  const seed=hashString(seedStr);
  const R=mulberry32(seed);
  const pick=(arr)=>arr[(R()*arr.length)|0];
  const rng=(lo,hi)=>lo+R()*(hi-lo);

  // ── PHYSICAL CONSTANTS (each universe has different laws) ──
  const dims={
    gravity: rng(-0.06,0.14),          // can be REPULSIVE in some universes
    viscosity: rng(0.86,0.995),        // how much momentum survives
    bondStrength: rng(0.02,0.30),      // how eagerly matter binds
    bondRange: rng(14,46),             // interaction radius
    thermal: rng(0.02,0.55),           // background agitation
    decay: rng(0.9990,1.0),            // whether matter is stable
    expansion: rng(-0.02,0.05),        // cosmological drift
    chirality: R()<0.5?-1:1,           // handedness of the universe
    fusion: rng(0,0.9),                // can elements combine?
    lightSpeed: rng(1.5,6),            // max propagation speed
  };

  // ── CHEMISTRY: how many elements, and how they feel about each other ──
  const nElem=2+((R()*7)|0);           // 2..8 element types
  const hueBase=R()*360;
  const elements=[];
  for(let i=0;i<nElem;i++){
    elements.push({
      id:i,
      glyph:ELEM_GLYPH[i%ELEM_GLYPH.length],
      hue:(hueBase+i*(360/nElem)+rng(-14,14)+360)%360,
      mass:rng(0.4,2.6),
      charge:rng(-1,1),
      reactivity:rng(0,1),
      abundance:rng(0.05,1),
    });
  }
  // interaction matrix: + attract, − repel. asymmetric = strange physics
  const M=[];
  for(let i=0;i<nElem;i++){ M.push([]); for(let j=0;j<nElem;j++){ M[i].push(rng(-1,1)); } }
  // some universes are SYMMETRIC (Newtonian-ish), some are not
  const symmetric=R()<0.45;
  if(symmetric){ for(let i=0;i<nElem;i++)for(let j=i+1;j<nElem;j++){ M[j][i]=M[i][j]; } }

  // ── DERIVED CHARACTER: what kind of cosmos is this? ──
  let avgAffinity=0,cnt=0;
  for(let i=0;i<nElem;i++)for(let j=0;j<nElem;j++){ avgAffinity+=M[i][j]; cnt++; }
  avgAffinity/=cnt;
  const traits=[];
  if(dims.gravity<0)traits.push("Repulsive gravity");
  else if(dims.gravity>0.09)traits.push("Heavy gravity");
  if(dims.thermal>0.4)traits.push("Hot & chaotic");
  else if(dims.thermal<0.1)traits.push("Cold & still");
  if(avgAffinity>0.15)traits.push("Cohesive matter");
  else if(avgAffinity<-0.15)traits.push("Unbinding matter");
  if(dims.viscosity>0.97)traits.push("Frictionless");
  if(dims.decay<0.9995)traits.push("Decaying matter");
  if(dims.fusion>0.6)traits.push("Fusion-rich");
  if(symmetric)traits.push("Symmetric laws"); else traits.push("Asymmetric laws");
  if(dims.expansion>0.03)traits.push("Expanding");
  else if(dims.expansion<0)traits.push("Contracting");
  if(nElem>=7)traits.push("Rich chemistry");
  else if(nElem<=3)traits.push("Sparse chemistry");

  // habitability heuristic: matter must bind, but not freeze or shred
  let hab=1;
  hab*= (avgAffinity>-0.1&&avgAffinity<0.5)?1:0.4;
  hab*= (dims.thermal>0.05&&dims.thermal<0.45)?1:0.45;
  hab*= (dims.viscosity>0.9)?1:0.6;
  hab*= (dims.decay>0.9995)?1:0.35;
  hab*= (nElem>=3)?1:0.6;
  hab=Math.max(0.02,Math.min(1,hab));

  return { seedStr, seed, name:seedToName(seed), dims, elements, M, symmetric, traits, habitability:hab, avgAffinity, R };
}

// ── Particle field ──
function seedParticles(U,W,H,count){
  const R=mulberry32(U.seed^0x9E3779B9);
  const ps=[];
  const totalAb=U.elements.reduce((a,e)=>a+e.abundance,0);
  for(let i=0;i<count;i++){
    // choose element by abundance
    let r=R()*totalAb, e=U.elements[0];
    for(const el of U.elements){ r-=el.abundance; if(r<=0){ e=el; break; } }
    ps.push({ x:R()*W, y:R()*H, vx:(R()-0.5)*1.2, vy:(R()-0.5)*1.2, e:e.id, age:0, bonds:0 });
  }
  return ps;
}

// ═══════════════════════════════════════════════════════════════
// LONGEVITY LAB (v6) — the Immortality half of Project Immortalis
// Each universe gets its OWN aging biology, derived from the seed.
// Real research (Dec 2026) is wired in as *evidence-tagged*
// interventions. The ARITHMETIC is a toy Gompertz-style model;
// the EVIDENCE TAGS and the research log are real and dated.
// Nothing here predicts anyone's lifespan.
// ═══════════════════════════════════════════════════════════════
const clamp=(x,lo,hi)=>Math.max(lo,Math.min(hi,x));
function gauss(R){ let u=0; while(u===0)u=R(); const v=R(); return Math.sqrt(-2*Math.log(u))*Math.cos(6.283185307*v); }
const fmtN=(n)=>n>=1e9?(n/1e9).toFixed(0)+" billion":n>=1e6?(n/1e6).toFixed(0)+" million":n>=1e3?Math.round(n).toLocaleString():String(n);

// Organ systems that can each fail. Shares/ageing-rate offsets are modelling assumptions.
const SYS=[
  {id:"cardio",name:"Heart & vessels",share:0.30,goff:0.003,color:"#ef4444"},
  {id:"organ",name:"Kidney, liver & other organs",share:0.14,goff:0.005,color:"#f59e0b"},
  {id:"cancer",name:"Cancer & immune decline",share:0.25,goff:-0.005,color:"#8b5cf6"},
  {id:"brain",name:"Brain & neurodegeneration",share:0.13,goff:0.012,color:"#0891b2"},
  {id:"frail",name:"Metabolic, muscle & bone frailty",share:0.18,goff:0.0,color:"#16a34a"},
];
const ALL=SYS.map(s=>s.id);
const CAUSES=[...SYS.map(s=>({name:s.name,color:s.color})),{name:"Accident / infection",color:"#64748b"},{name:"Treatment-related (surgery, rejection, reprogramming risk)",color:"#be185d"}];

// Evidence tiers. `tr` = how much of the reported effect the model carries over to healthy humans by default.
const TIERS={
  H:{label:"Strong human evidence",tr:1.0,color:"#16a34a"},
  T:{label:"Early human trial",tr:0.4,color:"#0891b2"},
  V:{label:"Veterinary pivotal trial",tr:0.35,color:"#6366f1"},
  M:{label:"Animal-only",tr:0.12,color:"#d97706"},
  S:{label:"Speculative",tr:0.05,color:"#dc2626"},
  W:{label:"What-if (not discounted)",tr:1.0,color:"#64748b"},
};
// fx types: slow (rate of biological ageing, from reported lifespan gain), haz (cut a system's hazard),
// ext (cut accident/infection hazard), reset (rewind biological age every N years, with a risk),
// repl (rescue an organ-failure death with a replacement: access/success chance, surgical risk, chronic cost)
const INTERVENTIONS=[
  {id:"prevent",name:"Healthy habits & risk-factor control",tier:"H",
   blurb:"Not smoking, exercise, weight, blood-pressure & lipid control.",
   real:"Harvard cohorts (Circulation, 2018) associate five healthy habits with roughly 12–14 extra years of life at age 50. Observational, so the model keeps only about a quarter of it (≈ +3 years from age 50). Unglamorous, and still the biggest real lever on this list.",
   fx:[{t:"haz",s:["cardio"],v:0.6},{t:"haz",s:["cancer"],v:0.3},{t:"haz",s:["frail"],v:0.35},{t:"haz",s:["brain"],v:0.15},{t:"ext",v:0.15}]},
  {id:"safety",name:"Fewer accidents & infections",tier:"H",
   blurb:"Vaccines, emergency care, safer roads and homes.",
   real:"Non-ageing death. It sets the ceiling for everything else — see the 'what-if' below.",
   fx:[{t:"ext",v:0.30}]},
  {id:"glp1h",name:"GLP-1 drugs — heart protection",tier:"H",
   blurb:"Semaglutide-class drugs, as already prescribed.",
   real:"Approved drugs. The SELECT trial found roughly 20% fewer major cardiovascular events in people with overweight and heart disease. A heart-risk result, not a lifespan trial.",
   fx:[{t:"haz",s:["cardio"],v:0.20}]},
  {id:"donor",name:"Human donor organ transplant",tier:"H",
   blurb:"Replace an organ when it fails.",
   real:"Works today, but donor supply is the limit — the model lets only ~25% of people receive one.",
   fx:[{t:"repl",s:"organ",to:35,risk:0.04,chronic:0.006,max:1,ok:0.25}]},
  {id:"xeno",name:"Gene-edited pig organs (xenotransplant)",tier:"T",
   blurb:"Pig kidneys as a supply-unlimited organ source.",
   real:"A patient lived 271 days dialysis-free on a pig kidney before a human transplant; another passed one year dialysis-free (Nov 2026). Trials are in kidney FAILURE — not healthy-ageing use. Immune suppression is a chronic cost.",
   fx:[{t:"repl",s:"organ",to:30,risk:0.06,chronic:0.008,max:2,ok:0.75}]},
  {id:"senolytic",name:"Senolytics (clear old cells)",tier:"T",
   blurb:"Dasatinib + quercetin and relatives.",
   real:"Lower senescent-cell burden in small human studies, but a Mayo osteoporosis phase 2 missed its main endpoint. Mouse studies look better than human ones so far.",
   fx:[{t:"slow",s:["cardio","organ","frail"],v:0.12}]},
  {id:"loyal",name:"Dog-longevity drug, if it works in people",tier:"V",
   blurb:"Loyal's LOY-002 for senior dogs, hypothetically translated.",
   real:"FDA accepted the safety package (Jan 2026); the efficacy trial (>1,300 dogs) has no published result. The 10% here is a PLACEHOLDER assumption, not data.",
   fx:[{t:"slow",s:ALL,v:0.10}]},
  {id:"rapa",name:"Rapamycin + trametinib",tier:"M",
   blurb:"Drug pair from Max Planck / Cologne (2025).",
   real:"About 30% longer lifespan in mice. No human lifespan data; rapamycin has real side-effects.",
   fx:[{t:"slow",s:ALL,gain:0.30}]},
  {id:"il11",name:"Block IL-11 (inflammation/fibrosis)",tier:"M",
   blurb:"Anti-IL-11 antibody.",
   real:"Roughly 22–25% longer mouse lifespan (Nature, 2024). Animal-only.",
   fx:[{t:"slow",s:["cardio","organ","frail"],gain:0.24}]},
  {id:"glp1m",name:"GLP-1 drugs — late-life ageing effect",tier:"M",
   blurb:"Semaglutide started in old mice.",
   real:"Median lifespan about 100 days longer in older female mice (Nature, Sept 2026). ~10% is my rough conversion of that. No human lifespan data.",
   fx:[{t:"slow",s:ALL,gain:0.10}]},
  {id:"repro",name:"Systemic partial reprogramming",tier:"M",
   blurb:"Periodic OSK-style cell rewinding, whole body.",
   real:"Encouraging but preliminary in animals. Humans so far: eye-only (ER-100). Risks: cancer and loss of cell identity; outcomes differ by cell type, and the brain is the hard case (modelled at 30% effect).",
   fx:[{t:"reset",s:["cardio","organ","frail","brain"],years:8,every:10,risk:0.006,brain:0.3,start:50}]},
  {id:"lab",name:"Lab-grown / printed organs",tier:"S",
   blurb:"Organs made to order, repeatable.",
   real:"Not demonstrated at human scale. Included so you can see how much your own optimism is carrying.",
   fx:[{t:"repl",s:"organ",to:20,risk:0.03,chronic:0.001,max:3,ok:0.9}]},
  {id:"halt",name:"WHAT-IF: ageing nearly stopped",tier:"W",
   blurb:"Thought experiment — 95% slower ageing everywhere.",
   real:"Not an intervention. It shows the wall that remains: accidents, infection and anything that isn't ageing.",
   fx:[{t:"slow",s:ALL,v:0.95}]},
];
const DEFAULT_SEL={prevent:true,glp1h:true,xeno:true,rapa:true};

function effTr(iv,opt){ if(iv.tier==="H"||iv.tier==="W")return 1; return Math.min(1,TIERS[iv.tier].tr*opt); }
function compileTx(list,opt){
  const idx={}; SYS.forEach((s,i)=>{idx[s.id]=i;});
  const rate=SYS.map(()=>1), hz=SYS.map(()=>1); let ext=1; const resets=[],repls=[];
  for(const iv of list){
    const tr=effTr(iv,opt);
    for(const f of iv.fx){
      if(f.t==="slow"){ const v=f.gain!=null?1-1/(1+f.gain):f.v; for(const s of f.s)rate[idx[s]]*=1-Math.min(0.97,v*tr); }
      else if(f.t==="haz"){ for(const s of f.s)hz[idx[s]]*=1-Math.min(0.95,f.v*tr); }
      else if(f.t==="ext"){ ext*=1-Math.min(0.95,f.v*tr); }
      else if(f.t==="reset"){ resets.push({...f,eff:tr,ids:f.s.map(s=>idx[s])}); }
      else if(f.t==="repl"){ repls.push({...f,k:idx[f.s],ok:Math.min(1,f.ok*tr)}); }
    }
  }
  return {rate,hz,ext,resets,repls,idx};
}

// Every universe has its own ageing biology. The mapping from physics to biology is INVENTED:
// hotter universes age faster, hostile universes have more accidents.
function expectedRemaining(bio,a){
  let S=1,E=0;
  for(let age=a;age<a+1200;age++){
    let h=bio.ext; for(const s of bio.systems)h+=s.B*Math.exp(s.g*age);
    const p=Math.exp(-h); E+=S*(1+p)/2; S*=p; if(S<1e-6)break;
  }
  return E;
}
function generateBiology(U){
  const R=mulberry32((U.seed^0xB10106E)>>>0);
  const D=U.dims;
  const thermalN=clamp((D.thermal-0.02)/0.53,0,1);
  const gamma=clamp(0.060+0.055*thermalN+(R()-0.5)*0.03,0.045,0.13);
  const ext=clamp(0.0005+0.006*Math.pow(1-U.habitability,1.5)+R()*0.0006,0.0005,0.0075);
  const h80=0.05*(0.7+0.9*R());
  let sh=SYS.map(s=>s.share*(0.8+0.4*R())); const tot=sh.reduce((a,b)=>a+b,0); sh=sh.map(x=>x/tot);
  const systems=SYS.map((s,i)=>{ const g=Math.max(0.03,gamma+s.goff); return {id:s.id,name:s.name,color:s.color,g,share:sh[i],B:sh[i]*h80/Math.exp(g*80)}; });
  const bio={seed:U.seed,gamma,ext,h80,systems,doubling:Math.LN2/gamma};
  bio.le20=20+expectedRemaining(bio,20);
  return bio;
}

// Seeded Monte-Carlo cohort. Same universe + same choices = same curves.
function simulateCohort(bio,list,cfg){
  const {n=2500,startAge=20,maxAge=300,treatFrom=50,opt=1,key="a"}=cfg;
  const R=mulberry32((bio.seed^hashString(key+"|"+startAge))>>>0);
  const tx=compileTx(list,opt);
  const S=bio.systems, nS=S.length;
  const ages=new Float32Array(n);
  const alive=new Float64Array(maxAge-startAge+1);
  const causeCt=new Array(nS+2).fill(0);
  let censored=0,nRes=0,nRep=0;
  const hk=new Float64Array(nS);
  for(let i=0;i<n;i++){
    const fr=Math.exp(0.3*gauss(R));
    const ba=new Float64Array(nS).fill(startAge);
    const cnt=tx.repls.map(()=>0);
    let chronic=0,age=startAge,dead=false,cause=-1;
    while(age<maxAge){
      alive[age-startAge]++;
      const treat=age>=treatFrom;
      let acute=0;
      if(treat){
        for(const r of tx.resets){
          const from=Math.max(r.start||0,treatFrom);
          if(age>=from&&((age-from)%r.every)===0){
            nRes++; acute+=r.risk;
            for(const k of r.ids){ const f=(S[k].id==="brain"&&r.brain!=null)?r.brain:1; ba[k]=Math.max(18,ba[k]-r.years*f*r.eff); }
          }
        }
      }
      const hExt=bio.ext*(treat?tx.ext:1);
      const hTreat=chronic+acute;
      let h=hExt+hTreat;
      for(let k=0;k<nS;k++){ hk[k]=S[k].B*fr*Math.exp(S[k].g*ba[k])*(treat?tx.hz[k]:1); h+=hk[k]; }
      if(R()<1-Math.exp(-h)){
        let pick=R()*h; cause=-1;
        for(let k=0;k<nS;k++){ pick-=hk[k]; if(pick<=0){ cause=k; break; } }
        if(cause<0){ cause=(R()*(hExt+hTreat)<hExt)?nS:nS+1; }
        // organ failure: a replacement may rescue (access/success chance, then surgical risk)
        let rescued=false;
        if(cause<nS){
          for(let j=0;j<tx.repls.length;j++){
            const rp=tx.repls[j];
            if(rp.k===cause&&cnt[j]<rp.max){
              cnt[j]++; nRep++;
              if(R()<rp.ok){ if(R()<rp.risk){ cause=nS+1; } else { ba[rp.k]=rp.to; chronic+=rp.chronic; rescued=true; } }
              break;
            }
          }
        }
        if(!rescued){ dead=true; ages[i]=age+0.5; break; }
      }
      for(let k=0;k<nS;k++)ba[k]+=treat?tx.rate[k]:1;
      age++;
    }
    if(dead){ if(cause>=0)causeCt[cause]++; }
    else { ages[i]=maxAge; censored++; }
  }
  const sorted=Array.from(ages).sort((a,b)=>a-b);
  const mean=sorted.reduce((a,b)=>a+b,0)/n;
  const q=(p)=>sorted[Math.min(n-1,Math.floor(p*n))];
  const curve=Array.from(alive,v=>v/n);
  const reach=(a)=>a-startAge>=0&&a-startAge<curve.length?curve[a-startAge]:0;
  return {n,startAge,maxAge,curve,mean,median:q(0.5),p90:q(0.9),max:sorted[n-1],censored,reach,causeCt,nRes,nRep};
}

// Longevity-escape-velocity toy: each calendar year costs 1 year of remaining life
// and progress adds r(t) years. "Escape" = progress outruns ageing for good.
function levModel(bio,p){
  const H=p.horizon; const rt=[];
  for(let t=0;t<=H;t++)rt.push(Math.min(p.rCap,p.r0*Math.pow(2,t/p.Td)));
  const ceilR=1/bio.ext; const ages=[20,30,40,50,60,70,80,90,100]; const out={};
  for(const a of ages){
    let Rm=expectedRemaining(bio,a); const line=[Rm]; let alive=true,deadAt=null;
    for(let t=0;t<H;t++){
      if(alive){
        Rm+=rt[t]-1;
        if(p.pkg&&t===p.pkgYear)Rm+=p.pkg;
        Rm=Math.min(Rm,ceilR);
        if(Rm<=0){ alive=false; deadAt=t+1; Rm=0; }
      }
      line.push(Rm);
    }
    out[a]={line,alive,deadAt};
  }
  const lev=rt.findIndex(v=>v>=1);
  return {rt,out,lev:lev<0?null:lev,ceilR,ages};
}

// Brain-emulation ladder — real organisms, real counts, honest status.
const LADDER=[
  {name:"C. elegans (worm)",neurons:302,syn:"~7,000 connections",state:"partial",
   text:"Wiring diagram complete since 1986. Even so, no simulation is known to reproduce the full range of the worm's behaviour — the map is not the mind."},
  {name:"Drosophila larva",neurons:3016,syn:"~548,000 synapses",state:"done",
   text:"Full synaptic map published in Science (2023)."},
  {name:"Larval zebrafish",neurons:100000,syn:"synapse map in progress",state:"progress",
   text:"Whole-brain activity imaging is routine; a full synaptic connectome is still being assembled."},
  {name:"Adult fruit fly",neurons:139000,syn:"~50 million synapses",state:"contested",
   text:"FlyWire connectome (2024). In March 2026 Eon Systems showed a connectome-driven virtual fly walking and grooming. Critics argue this is not an upload, and an eLife reviewed preprint (\"The digital sphinx\") asks whether connectome models are specific to the animal at all."},
  {name:"Mouse",neurons:70e6,syn:"order of 10¹¹",state:"future",
   text:"E11 Bio's PRISM aims at a mouse connectome in roughly 5 years — a company target; other researchers expect a decade or more."},
  {name:"Human",neurons:86e9,syn:"order of 10¹⁴ (estimates vary)",state:"future",
   text:"No method exists to image a whole human brain at synaptic resolution, and no way to test whether a copy would be someone."},
];
const LSTATE={done:["Mapped","#16a34a"],partial:["Mapped, not emulated","#65a30d"],contested:["Contested","#d97706"],progress:["In progress","#0891b2"],future:["Not yet possible","#dc2626"]};

// Research log: real, dated, sourced. Company-reported results are labelled as such.
const RESEARCH=[
  {date:"Dec 2026",tier:"T",title:"Pig kidney passes one year dialysis-free",
   text:"A recipient of an eGenesis gene-edited kidney passed one year dialysis-free (announced Nov 2026); a 33-patient trial is expected in early 2027. Separately, another patient lived 271 days on a pig kidney before receiving a human one.",
   links:[["ACS Brief, Dec 2026","https://www.facs.org/for-medical-professionals/news-publications/news-and-articles/acs-brief/december-1-2026-issue/kidney-xenotransplantation-reaches-two-major-clinical-milestones/"]]},
  {date:"Nov 2026",tier:"M",title:"Partial reprogramming outcomes depend on cell type",
   text:"A new preprint finds a younger epigenetic age does not mean better function in every cell type — the reason the epigenetic-noise tab separates 'clock' from 'identity'.",
   links:[["Lifespan.io summary","https://lifespan.io/partial-reprogrammings-outcome-depends-on-cell-type/"]]},
  {date:"Oct 2026",tier:"T",title:"First human data for partial reprogramming (ER-100, eye)",
   text:"Life Biosciences reported 3 glaucoma patients at a low dose: well tolerated through day 56, visual-field improvement in 2 of 3. Company-reported, no control group, tiny. Cancer risk remains the central safety question. A safety committee recommended a higher dose.",
   links:[["Lifespan.io","https://lifespan.io/life-biosciences-announces-first-in-human-phase-1-trial-data/"],["Fight Aging!","https://www.fightaging.org/archives/2026/10/life-biosciences-reports-initial-results-from-the-first-reprogramming-trial/"]]},
  {date:"Sep 2026",tier:"M",title:"Semaglutide late in life extends lifespan in old mice",
   text:"NIH-funded study (Nature): roughly 100 extra days of median lifespan in older female mice. Mice only.",
   links:[["NIH news release","https://nih.gov/news-events/news-releases/glp-1-treatment-late-life-extends-lifespan-animal-model"]]},
  {date:"Aug 2026",tier:"T",title:"XPRIZE Healthspan names 20 finalists ($101M prize)",
   text:"Ten teams received $1M. Trials run 2026–2029 in adults 50–90; the target is restoring muscle, cognition and immune function by 10–20 years within a year of treatment. Grand prize 2030.",
   links:[["XPRIZE","https://www.xprize.org/news/20-healthspan-finalist-teams-advance-in-the-race-to-extend-healthy-aging"]]},
  {date:"Jun 2026",tier:"T",title:"NewLimit raises $435M for liver reprogramming",
   text:"Aims at human trials in 2027 for a liver-targeted therapy. A funding milestone, not an efficacy result.",
   links:[["Longevity.Technology","https://longevity.technology/news/no-limits-newlimit-lands-435m-ahead-of-human-trials/"]]},
  {date:"Mar 2026",tier:"S",title:"Connectome-driven virtual fruit fly (Eon Systems) — contested",
   text:"Closed-loop simulation of the FlyWire connectome driving a simulated body. Supporters call it a first; critics call 'uploaded' misleading.",
   links:[["The Register","https://www.theregister.com/2026/03/16/digital_fruit_fly_brain_model/"],["Carboncopies critique","https://carboncopies.org/Blog/Posts/FruitFlyNotUploaded/Post/"],["eLife reviewed preprint","https://elifesciences.org/reviewed-preprints/111516v1/reviews"]]},
  {date:"Jan 2026",tier:"V",title:"FDA accepts safety package for Loyal's senior-dog drug",
   text:"Would be the first lifespan-extension approval in any species if the efficacy trial succeeds. No efficacy result yet.",
   links:[["Loyal","https://loyal.com/posts/loy-002-tas-announcement"],["Longevity.Technology","https://longevity.technology/news/fda-clears-safety-step-for-loyals-senior-dog-longevity-drug/"]]},
  {date:"2025",tier:"M",title:"Rapamycin + trametinib: ~30% longer mouse lifespan",
   text:"Max Planck Institute for Biology of Ageing / Cologne. Mice only.",
   links:[["Max Planck press release","https://www.mpg.de/24780640/live-longer"]]},
  {date:"2025",tier:"S",title:"State of Brain Emulation Report",
   text:"A survey of where whole-brain emulation actually stands, rung by rung.",
   links:[["arXiv 2510.15745","https://arxiv.org/abs/2510.15745"]]},
  {date:"Ongoing",tier:"T",title:"TAME (metformin) — still no efficacy result",
   text:"The landmark human trial of a drug aimed at ageing itself remains an unfinished test, not a result.",
   links:[["AFAR","https://www.afar.org/research/TAME/"]]},
  {date:"Always",tier:"H",title:"The record has not moved: Jeanne Calment, 122 years 164 days (1997)",
   text:"Average life expectancy has risen for 160+ years, but no treatment has been shown to raise the maximum. Nobody has approved a drug for 'ageing'.",
   links:[]},
  {date:"Theory",tier:"S",title:"Information theory of ageing (Sinclair lab, Cell 2023)",
   text:"Proposes that loss of epigenetic information drives ageing and that a backup copy permits reversal. Influential and contested; it is the idea the epigenetic-noise tab dramatises.",
   links:[]},
];

// ═══ UI ═════════════════════════════════════════════════════════
const LT={text:"#0f172a",muted:"#64748b",faint:"#94a3b8",accent:"#6366f1",border:"#e5e9f0"};
const lpanel={background:"#fff",borderRadius:12,border:`1px solid ${LT.border}`,boxShadow:"0 1px 3px rgba(15,23,42,0.05)"};
const lbtn=(a,c=LT.accent)=>({padding:"6px 11px",borderRadius:7,border:`1.5px solid ${a?c:LT.border}`,background:a?c+"14":"#fff",color:a?c:LT.muted,cursor:"pointer",fontSize:10,fontWeight:600});
function TierBadge({tier}){ const t=TIERS[tier]; return <span style={{fontSize:8,padding:"2px 6px",borderRadius:20,background:t.color+"1a",color:t.color,fontWeight:700,whiteSpace:"nowrap"}}>{t.label}</span>; }

function LineChart({series,xmin,xmax,ymin=0,ymax=1,w=560,h=240,xlabel,ylabel,vlines=[],hlines=[],xticks,yticks,yfmt}){
  const pad={l:40,r:12,t:10,b:30};
  const X=v=>pad.l+(v-xmin)/(xmax-xmin)*(w-pad.l-pad.r);
  const Y=v=>pad.t+(1-(v-ymin)/(ymax-ymin))*(h-pad.t-pad.b);
  const xt=xticks||Array.from({length:6},(_,i)=>Math.round(xmin+(xmax-xmin)*i/5));
  const yt=yticks||[0,0.25,0.5,0.75,1].map(f=>ymin+(ymax-ymin)*f);
  return(
    <svg viewBox={`0 0 ${w} ${h}`} style={{width:"100%",display:"block"}}>
      {yt.map((v,i)=>(<g key={"y"+i}><line x1={pad.l} x2={w-pad.r} y1={Y(v)} y2={Y(v)} stroke="#eef2f6"/><text x={pad.l-5} y={Y(v)+3} fontSize="8" fill={LT.faint} textAnchor="end">{yfmt?yfmt(v):(Math.abs(v)<=1?Math.round(v*100)+"%":Math.round(v))}</text></g>))}
      {xt.map((v,i)=>(<text key={"x"+i} x={X(v)} y={h-pad.b+12} fontSize="8" fill={LT.faint} textAnchor="middle">{v}</text>))}
      {vlines.map((v,i)=>(<g key={"v"+i}><line x1={X(v.x)} x2={X(v.x)} y1={pad.t} y2={h-pad.b} stroke={v.color||"#94a3b8"} strokeDasharray="3 3"/><text x={X(v.x)>w*0.62?X(v.x)-3:X(v.x)+3} y={pad.t+9} fontSize="8" fill={v.color||"#64748b"} textAnchor={X(v.x)>w*0.62?"end":"start"}>{v.label}</text></g>))}
      {hlines.map((v,i)=>(<g key={"h"+i}><line x1={pad.l} x2={w-pad.r} y1={Y(v.y)} y2={Y(v.y)} stroke={v.color||"#94a3b8"} strokeDasharray="3 3"/><text x={w-pad.r-2} y={Y(v.y)-3} fontSize="8" fill={v.color||"#64748b"} textAnchor="end">{v.label}</text></g>))}
      {series.map((s,i)=>{ let d=""; s.pts.forEach(([x,y],j)=>{ if(x<xmin||x>xmax)return; d+=(d?"L":"M")+X(x).toFixed(1)+","+Y(clamp(y,ymin,ymax)).toFixed(1); }); return <path key={i} d={d} fill="none" stroke={s.color} strokeWidth={s.width||1.8} opacity={s.opacity||1}/>; })}
      {xlabel&&<text x={(pad.l+w-pad.r)/2} y={h-3} fontSize="9" fill={LT.muted} textAnchor="middle">{xlabel}</text>}
      {ylabel&&<text x={9} y={(pad.t+h-pad.b)/2} fontSize="9" fill={LT.muted} textAnchor="middle" transform={`rotate(-90 9 ${(pad.t+h-pad.b)/2})`}>{ylabel}</text>}
    </svg>
  );
}

function CauseBar({label,res}){
  const tot=res.causeCt.reduce((a,b)=>a+b,0)||1;
  return(
    <div style={{marginBottom:8}}>
      <div style={{fontSize:9,color:LT.muted,marginBottom:3}}>{label}</div>
      <div style={{display:"flex",height:14,borderRadius:4,overflow:"hidden",background:"#f1f5f9"}}>
        {res.causeCt.map((c,i)=>c>0&&(<div key={i} title={`${CAUSES[i].name}: ${(c/tot*100).toFixed(0)}%`} style={{width:`${c/tot*100}%`,background:CAUSES[i].color}}/>))}
      </div>
    </div>
  );
}

function LongevityLab({U}){
  const [sub,setSub]=useState("cohort");
  const [sel,setSel]=useState(DEFAULT_SEL);
  const [opt,setOpt]=useState(1);
  const [from,setFrom]=useState(50);
  const [lev,setLev]=useState({r0:0.25,Td:20,pkgOn:true,pkgYear:10});
  const bio=useMemo(()=>generateBiology(U),[U]);
  const list=useMemo(()=>INTERVENTIONS.filter(iv=>sel[iv.id]),[sel]);
  const base=useMemo(()=>simulateCohort(bio,[],{startAge:20,key:"base",treatFrom:from,opt}),[bio,from,opt]);
  const tx=useMemo(()=>simulateCohort(bio,list,{startAge:20,key:"tx",treatFrom:from,opt}),[bio,list,from,opt]);
  const gain60=useMemo(()=>{
    if(sub!=="lev")return 0;
    const b=simulateCohort(bio,[],{n:1200,startAge:60,key:"b60",treatFrom:60,opt});
    const t=simulateCohort(bio,list,{n:1200,startAge:60,key:"t60",treatFrom:60,opt});
    return t.mean-b.mean;
  },[sub,bio,list,opt]);
  const levRes=useMemo(()=>sub==="lev"?levModel(bio,{r0:lev.r0,Td:lev.Td,rCap:3,horizon:80,pkg:lev.pkgOn?Math.max(0,gain60):0,pkgYear:lev.pkgYear}):null,[sub,bio,lev,gain60]);

  const subs=[["cohort","📈 Cohort lab"],["lev","🚀 Escape velocity"],["brain","🧠 Brain ladder"],["epi","🧬 Epigenetic noise"],["log","📰 Research log"]];
  const xmax=clamp(Math.ceil(Math.max(130,tx.p90+30,base.p90+30)/10)*10,100,tx.maxAge);
  const pct=(v)=>(v*100).toFixed(v<0.1&&v>0?1:0)+"%";
  const gainMean=tx.mean-base.mean;

  return(
    <div style={{maxWidth:1040,margin:"0 auto"}}>
      <div style={{display:"flex",gap:6,justifyContent:"center",marginBottom:10,flexWrap:"wrap"}}>
        {subs.map(([id,l])=>(<button key={id} onClick={()=>setSub(id)} style={lbtn(sub===id,"#0f766e")}>{l}</button>))}
      </div>

      <div style={{...lpanel,padding:"9px 14px",marginBottom:10,background:"#f0fdfa",borderLeft:"3px solid #0f766e",fontSize:10,color:LT.muted,lineHeight:1.65}}>
        <b style={{color:"#0f766e"}}>Real vs modelled.</b> The evidence tags, numbers cited and research log are real (as of Dec 2026, from news and press releases — company-reported results are labelled). The cohort arithmetic is a toy Gompertz-style model whose effect sizes are <i>my assumptions</i>, discounted by evidence tier. It shows which assumptions matter; it predicts nobody's lifespan. Years here are anchored to human values so the curves are readable.
      </div>

      {sub==="cohort"&&(
        <div style={{display:"flex",gap:12,flexWrap:"wrap"}}>
          <div style={{flex:"1 1 320px",maxWidth:400,display:"flex",flexDirection:"column",gap:10}}>
            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:10,letterSpacing:2,color:LT.faint,fontWeight:600}}>NATIVE BIOLOGY OF {U.name.toUpperCase()}</div>
              <div style={{display:"flex",gap:8,flexWrap:"wrap",marginTop:8}}>
                {[["Life expectancy at 20",bio.le20.toFixed(0)+" yrs","#0f766e"],["Mortality doubles every",bio.doubling.toFixed(1)+" yrs","#6366f1"],["Accident hazard",(bio.ext*100).toFixed(2)+"%/yr","#64748b"]].map(([l,v,c])=>(
                  <div key={l} style={{...lpanel,padding:"5px 9px",boxShadow:"none"}}><div style={{fontSize:8,color:LT.faint}}>{l}</div><div style={{fontSize:14,fontWeight:800,color:c}}>{v}</div></div>))}
              </div>
              <div style={{fontSize:9,color:LT.muted,lineHeight:1.6,marginTop:8}}>Derived from the seed: hotter universes age faster, hostile ones have more accidents. <i>That mapping is invented</i> — only the human calibration (mortality doubling about every 8 years) is real.</div>
            </div>

            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:10,letterSpacing:2,color:LT.faint,fontWeight:600,marginBottom:8}}>YOUR ASSUMPTIONS</div>
              <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between"}}><span>Optimism (animal/early results carry over)</span><b>×{opt.toFixed(2)}</b></div>
              <input type="range" min={0.25} max={3} step={0.05} value={opt} onChange={e=>setOpt(+e.target.value)} style={{width:"100%",accentColor:LT.accent}}/>
              <div style={{fontSize:9,color:LT.faint,marginBottom:8}}>Default ×1 carries ~12% of an animal-only result, ~40% of an early-human one. Proven-in-humans effects are never discounted.</div>
              <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between"}}><span>Treatment starts at age</span><b>{from}</b></div>
              <input type="range" min={30} max={90} step={1} value={from} onChange={e=>setFrom(+e.target.value)} style={{width:"100%",accentColor:LT.accent}}/>
            </div>

            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:10,letterSpacing:2,color:LT.faint,fontWeight:600,marginBottom:8}}>INTERVENTIONS · tick to combine</div>
              {INTERVENTIONS.map(iv=>(
                <label key={iv.id} style={{display:"flex",gap:8,padding:"7px 0",borderTop:`1px solid ${LT.border}`,cursor:"pointer",alignItems:"flex-start"}}>
                  <input type="checkbox" checked={!!sel[iv.id]} onChange={e=>setSel(s=>({...s,[iv.id]:e.target.checked}))} style={{marginTop:2}}/>
                  <div style={{flex:1}}>
                    <div style={{display:"flex",gap:6,alignItems:"center",flexWrap:"wrap"}}><span style={{fontSize:11,fontWeight:700}}>{iv.name}</span><TierBadge tier={iv.tier}/></div>
                    <div style={{fontSize:9,color:LT.muted,lineHeight:1.55,marginTop:2}}>{iv.real}</div>
                  </div>
                </label>))}
            </div>
          </div>

          <div style={{flex:"1 1 480px",maxWidth:640,display:"flex",flexDirection:"column",gap:10}}>
            <div style={{...lpanel,padding:14}}>
              <div style={{display:"flex",justifyContent:"space-between",alignItems:"baseline",flexWrap:"wrap",gap:6}}>
                <div style={{fontSize:13,fontWeight:800}}>Survival of {tx.n.toLocaleString()} people from age 20</div>
                <div style={{fontSize:10,color:LT.muted}}><span style={{color:"#94a3b8"}}>━ baseline</span> &nbsp; <span style={{color:LT.accent}}>━ with your package</span></div>
              </div>
              <LineChart
                series={[{pts:base.curve.map((v,i)=>[20+i,v]),color:"#94a3b8"},{pts:tx.curve.map((v,i)=>[20+i,v]),color:LT.accent,width:2.2}]}
                xmin={20} xmax={xmax} xlabel="age" ylabel="still alive"
                vlines={xmax>=122?[{x:122,label:"Calment 122 (real record)",color:"#dc2626"}]:[]}/>
              <div style={{fontSize:10,color:LT.muted,marginTop:4}}>
                Your package changes mean lifespan by <b style={{color:gainMean>0.5?"#0f766e":LT.muted}}>{gainMean>=0?"+":""}{gainMean.toFixed(1)} years</b> in this universe, under these assumptions.
              </div>
            </div>

            <div style={{...lpanel,padding:14}}>
              <table style={{width:"100%",borderCollapse:"collapse",fontSize:10}}>
                <thead><tr style={{color:LT.faint,textAlign:"left"}}><th style={{padding:"3px 0"}}></th><th>Baseline</th><th>With package</th></tr></thead>
                <tbody>
                  {[["Mean age at death",r=>(r.censored?"≥":"")+r.mean.toFixed(1)],["Median",r=>r.median.toFixed(1)],["90th percentile",r=>r.p90.toFixed(1)],["Oldest of cohort",r=>(r.censored?"≥":"")+r.max.toFixed(0)],["Reach 100",r=>pct(r.reach(100))],["Reach 122 (Calment)",r=>pct(r.reach(122))],["Reach 200",r=>pct(r.reach(200))]].map(([l,f])=>(
                    <tr key={l} style={{borderTop:`1px solid ${LT.border}`}}><td style={{padding:"4px 0",color:LT.muted}}>{l}</td><td>{f(base)}</td><td style={{fontWeight:700}}>{f(tx)}</td></tr>))}
                </tbody>
              </table>
              {tx.censored>0&&<div style={{fontSize:9,color:LT.faint,marginTop:6}}>{tx.censored} of {tx.n} are still alive at the simulation cap of {tx.maxAge}; means shown are lower bounds (≥).</div>}
            </div>

            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:12,fontWeight:800,marginBottom:2}}>What kills them</div>
              <div style={{fontSize:10,color:LT.muted,marginBottom:8}}>Fix one failure mode and another becomes the limit. The brain has no replacement part.</div>
              <CauseBar label="Baseline" res={base}/>
              <CauseBar label="With your package" res={tx}/>
              <div style={{display:"flex",gap:10,flexWrap:"wrap",marginTop:4}}>
                {CAUSES.map(c=>(<span key={c.name} style={{fontSize:8,color:LT.muted,display:"flex",alignItems:"center",gap:3}}><span style={{width:8,height:8,background:c.color,borderRadius:2,display:"inline-block"}}/>{c.name}</span>))}
              </div>
              <div style={{fontSize:9,color:LT.faint,marginTop:8}}>Try ticking only "WHAT-IF: ageing nearly stopped": lifespan is then set by accidents — ageless is not the same as immortal.</div>
            </div>
          </div>
        </div>
      )}

      {sub==="lev"&&levRes&&(
        <div style={{display:"flex",gap:12,flexWrap:"wrap"}}>
          <div style={{flex:"1 1 300px",maxWidth:380,display:"flex",flexDirection:"column",gap:10}}>
            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:13,fontWeight:800,marginBottom:4}}>Longevity escape velocity</div>
              <div style={{fontSize:10,color:LT.muted,lineHeight:1.7,marginBottom:10}}>Every calendar year uses up one year of your remaining life. Medicine adds r years back. If r reaches 1 and stays there, your remaining life stops shrinking. The race is between those two numbers — and nobody knows how fast r will climb. Kurzweil expects escape within this decade or so; sceptics such as Kaeberlein doubt it is near. This panel does not take a side — it shows which assumption decides the outcome.</div>
              <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between"}}><span>r today (years gained per year)</span><b>{lev.r0.toFixed(2)}</b></div>
              <input type="range" min={0.05} max={0.8} step={0.01} value={lev.r0} onChange={e=>setLev(l=>({...l,r0:+e.target.value}))} style={{width:"100%",accentColor:LT.accent}}/>
              <div style={{fontSize:9,color:LT.faint,marginBottom:8}}>Real anchor: best-practice life expectancy has risen about 0.25 yr per year for 160 years (Oeppen &amp; Vaupel, Science 2002). That is the past average, not a forecast.</div>
              <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between"}}><span>r doubles every</span><b>{lev.Td} yrs</b></div>
              <input type="range" min={4} max={80} step={1} value={lev.Td} onChange={e=>setLev(l=>({...l,Td:+e.target.value}))} style={{width:"100%",accentColor:LT.accent}}/>
              <div style={{fontSize:9,color:LT.faint,marginBottom:8}}>Pure assumption. 80 ≈ almost no acceleration.</div>
              <label style={{display:"flex",gap:6,alignItems:"center",fontSize:10,color:LT.muted,cursor:"pointer"}}><input type="checkbox" checked={lev.pkgOn} onChange={e=>setLev(l=>({...l,pkgOn:e.target.checked}))}/>Add my Cohort-lab package as a one-time step</label>
              {lev.pkgOn&&(<>
                <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between",marginTop:6}}><span>…arriving in year</span><b>{lev.pkgYear}</b></div>
                <input type="range" min={0} max={40} step={1} value={lev.pkgYear} onChange={e=>setLev(l=>({...l,pkgYear:+e.target.value}))} style={{width:"100%",accentColor:LT.accent}}/>
                <div style={{fontSize:9,color:LT.faint}}>Measured gain for a 60-year-old in this universe: <b>{Math.max(0,gain60).toFixed(1)} yrs</b> (uses your tier assumptions).</div>
              </>)}
            </div>
            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:10,letterSpacing:2,color:LT.faint,fontWeight:600,marginBottom:6}}>WHO ESCAPES?</div>
              {levRes.ages.map(a=>{ const o=levRes.out[a]; return(
                <div key={a} style={{display:"flex",justifyContent:"space-between",fontSize:10,padding:"3px 0",borderTop:`1px solid ${LT.border}`}}>
                  <span style={{color:LT.muted}}>Age {a} today</span>
                  <span style={{fontWeight:700,color:o.alive?"#16a34a":"#dc2626"}}>{o.alive?"still ahead in year 80":`runs out in year ${o.deadAt}`}</span>
                </div>); })}
              <div style={{fontSize:9,color:LT.faint,marginTop:8,lineHeight:1.6}}>These are <i>expected</i> remaining lives — a mean-field toy, not a promise to any individual. Even with ageing beaten, accident hazard here caps expected remaining life near {Math.round(levRes.ceilR)} years.</div>
            </div>
          </div>
          <div style={{flex:"1 1 480px",maxWidth:640,display:"flex",flexDirection:"column",gap:10}}>
            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:12,fontWeight:800,marginBottom:2}}>Expected remaining life, year by year</div>
              <LineChart
                series={levRes.ages.map((a,i)=>({pts:levRes.out[a].line.map((v,t)=>[t,v]),color:`hsl(${200+i*18},65%,${40+i*2}%)`,width:1.6}))}
                xmin={0} xmax={80} ymin={0} ymax={Math.min(levRes.ceilR,Math.max(120,...levRes.ages.map(a=>Math.max(...levRes.out[a].line)))*1.05)}
                xlabel="years from now" ylabel="remaining years" yfmt={v=>Math.round(v)}
                vlines={levRes.lev!=null?[{x:levRes.lev,label:`r reaches 1 (year ${levRes.lev})`,color:"#0f766e"}]:[]}/>
              <div style={{fontSize:9,color:LT.faint}}>One line per starting age (20 → 100). Lines that touch zero have run out; lines that turn upward have escaped.</div>
            </div>
            <div style={{...lpanel,padding:14}}>
              <div style={{fontSize:12,fontWeight:800,marginBottom:2}}>The speed of progress, r(t)</div>
              <LineChart
                series={[{pts:levRes.rt.map((v,t)=>[t,v]),color:"#0f766e",width:2.2}]}
                xmin={0} xmax={80} ymin={0} ymax={3} yticks={[0,0.5,1,1.5,2,3]} xlabel="years from now" ylabel="years gained per year" yfmt={v=>v.toFixed(1)}
                hlines={[{y:1,label:"escape velocity = 1",color:"#dc2626"}]}/>
              <div style={{fontSize:10,color:LT.muted}}>{levRes.lev!=null?<>With these settings r crosses 1 in <b>year {levRes.lev}</b>. Everyone whose remaining life lasts that long is carried over the line.</>:<>With these settings r never reaches 1 within 80 years.</>}</div>
            </div>
          </div>
        </div>
      )}

      {sub==="brain"&&(
        <div style={{maxWidth:820,margin:"0 auto",display:"flex",flexDirection:"column",gap:10}}>
          <div style={{...lpanel,padding:14}}>
            <div style={{fontSize:13,fontWeight:800,marginBottom:2}}>The brain-emulation ladder</div>
            <div style={{fontSize:10,color:LT.muted,marginBottom:12,lineHeight:1.65}}>The "upload the mind" route is a climb up real organisms. Bars are on a log scale: each notch is ten times more neurons. The step from a fruit fly to a mouse is about 500×, and from a mouse to a human about 1,200×.</div>
            {LADDER.map((r,i)=>{ const st=LSTATE[r.state]; const w=Math.log10(r.neurons)/11*100; const prev=i>0?r.neurons/LADDER[i-1].neurons:null; return(
              <div key={r.name} style={{padding:"10px 0",borderTop:i?`1px solid ${LT.border}`:"none"}}>
                <div style={{display:"flex",alignItems:"baseline",gap:8,flexWrap:"wrap",marginBottom:4}}>
                  <span style={{fontSize:12,fontWeight:800}}>{r.name}</span>
                  <span style={{fontSize:10,color:LT.muted,fontFamily:"monospace"}}>{fmtN(r.neurons)} neurons · {r.syn}</span>
                  <span style={{fontSize:8,padding:"2px 7px",borderRadius:20,background:st[1]+"1a",color:st[1],fontWeight:700}}>{st[0]}</span>
                  {prev&&<span style={{fontSize:9,color:LT.faint}}>{prev>=100?"≈"+Math.round(prev).toLocaleString():prev.toFixed(prev<10?1:0)}× the rung below</span>}
                </div>
                <div style={{height:8,background:"#f1f5f9",borderRadius:4,overflow:"hidden",marginBottom:5}}><div style={{width:`${w}%`,height:"100%",background:st[1],opacity:0.75}}/></div>
                <div style={{fontSize:10,color:LT.muted,lineHeight:1.65}}>{r.text}</div>
              </div>);})}
          </div>
          <div style={{...lpanel,padding:14,borderLeft:"3px solid #dc2626"}}>
            <div style={{fontSize:12,fontWeight:800,color:"#dc2626",marginBottom:6}}>Four gaps a connectome alone does not close</div>
            <div style={{fontSize:10,color:LT.muted,lineHeight:1.75}}>
              <b>Structure</b> — the wiring map, which exists for small animals only. <b>Dynamics</b> — neuromodulators, glia, ion-channel states and plasticity are not in a wiring diagram. <b>Body and world</b> — a mind is a loop through a body; the fly result needed a simulated body. <b>Identity</b> — nobody can currently test whether a copy is <i>you</i> or only behaves like you; consciousness cannot be verified from outside. Of the four, only the first is a measurement problem.
            </div>
          </div>
        </div>
      )}

      {sub==="epi"&&<EpiPanel U={U} bio={bio}/>}

      {sub==="log"&&(
        <div style={{maxWidth:820,margin:"0 auto",display:"flex",flexDirection:"column",gap:8}}>
          <div style={{fontSize:10,color:LT.muted,textAlign:"center",marginBottom:2}}>Checked December 2026. Results from press releases are labelled as such; none of this is medical advice.</div>
          {RESEARCH.map(r=>(
            <div key={r.title} style={{...lpanel,padding:"11px 14px"}}>
              <div style={{display:"flex",gap:8,alignItems:"center",flexWrap:"wrap",marginBottom:3}}>
                <span style={{fontSize:9,fontFamily:"monospace",color:LT.faint}}>{r.date}</span>
                <span style={{fontSize:12,fontWeight:700}}>{r.title}</span>
                <TierBadge tier={r.tier}/>
              </div>
              <div style={{fontSize:10,color:LT.muted,lineHeight:1.65}}>{r.text}</div>
              {r.links.length>0&&<div style={{marginTop:4,display:"flex",gap:10,flexWrap:"wrap"}}>{r.links.map(([t,u])=>(<a key={u} href={u} target="_blank" rel="noreferrer" style={{fontSize:9,color:LT.accent}}>{t} ↗</a>))}</div>}
            </div>))}
        </div>
      )}
    </div>
  );
}

// Information theory of ageing, dramatised. ILLUSTRATIVE — the cell types are invented.
const CELLTYPES=[
  {name:"Cell type A",qClock:0.85,qId:0.80,loss:0.00,note:"Clock and identity both recover."},
  {name:"Cell type B",qClock:0.85,qId:0.30,loss:0.04,note:"Clock looks young; function only partly returns."},
  {name:"Cell type C",qClock:0.85,qId:0.10,loss:0.15,note:"Clock looks young, but identity is eroded."},
];
function EpiPanel({U,bio}){
  const [age,setAge]=useState(70);
  const [div,setDiv]=useState(30);
  const [ct,setCt]=useState(1);
  const [rep,setRep]=useState(false);
  const COLS=24,ROWS=14;
  const sites=useMemo(()=>{
    const R=mulberry32((U.seed^0xE91)>>>0); const a=[];
    for(let i=0;i<COLS*ROWS;i++){ const r=R(); a.push({u:R(),v:R(),w:R(),z:R(),kind:r<0.55?"clock":r<0.70?"id":"bulk"}); }
    return a;
  },[U]);
  const rate=0.8+14*(bio.gamma-0.045);
  const pFlip=0.5*(1-Math.exp(-rate*(age+0.6*div)/100));
  const C=CELLTYPES[ct];
  const state=sites.map(s=>{
    let bad=s.u<pFlip;
    if(rep){
      if(s.kind==="id"){ if(bad)bad=!(s.w<C.qId); else if(s.z<C.loss)bad=true; }
      else if(bad)bad=!(s.v<C.qClock);
    }
    return bad;
  });
  const clockIdx=sites.map((s,i)=>s.kind==="clock"?i:-1).filter(i=>i>=0);
  const idIdx=sites.map((s,i)=>s.kind==="id"?i:-1).filter(i=>i>=0);
  const m=clockIdx.filter(i=>state[i]).length/clockIdx.length;
  const idIntact=1-idIdx.filter(i=>state[i]).length/idIdx.length;
  const apparent=m<0.49?-Math.log(1-2*m)/rate*100:150;
  const color=(s,i)=>state[i]?"#ef4444":s.kind==="id"?"#f59e0b":s.kind==="clock"?"#3b82f6":"#cbd5e1";
  return(
    <div style={{maxWidth:900,margin:"0 auto",display:"flex",gap:12,flexWrap:"wrap"}}>
      <div style={{flex:"1 1 420px",...lpanel,padding:14}}>
        <div style={{fontSize:13,fontWeight:800,marginBottom:2}}>Epigenetic noise — the information theory of ageing</div>
        <div style={{fontSize:10,color:LT.muted,lineHeight:1.65,marginBottom:10}}>Each square is a switch in a cell's epigenetic "score". Over time random errors flip them <span style={{color:"#ef4444"}}>(red)</span>. The idea (Sinclair lab, 2023) is that a youthful backup of the score survives, so a partial reprogramming pulse might restore it. <span style={{color:"#3b82f6"}}>Blue</span> = clock sites (what an epigenetic clock reads), <span style={{color:"#f59e0b"}}>amber</span> = identity sites (what makes the cell the kind of cell it is), grey = the rest.</div>
        <div style={{display:"grid",gridTemplateColumns:`repeat(${COLS},1fr)`,gap:2}}>
          {sites.map((s,i)=>(<div key={i} style={{aspectRatio:"1",background:color(s,i),borderRadius:2,opacity:state[i]?1:0.85}}/>))}
        </div>
        <div style={{display:"flex",gap:8,flexWrap:"wrap",marginTop:10}}>
          {[["Apparent epigenetic age",apparent>=150?"150+":apparent.toFixed(0),"#3b82f6"],["Clock-site errors",(m*100).toFixed(0)+"%","#ef4444"],["Cell identity intact",(idIntact*100).toFixed(0)+"%",idIntact>0.8?"#16a34a":"#d97706"]].map(([l,v,c])=>(
            <div key={l} style={{...lpanel,padding:"5px 10px",boxShadow:"none"}}><div style={{fontSize:8,color:LT.faint}}>{l}</div><div style={{fontSize:15,fontWeight:800,color:c}}>{v}</div></div>))}
        </div>
      </div>
      <div style={{flex:"1 1 280px",maxWidth:340,display:"flex",flexDirection:"column",gap:10}}>
        <div style={{...lpanel,padding:14}}>
          <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between"}}><span>Chronological age</span><b>{age}</b></div>
          <input type="range" min={0} max={120} value={age} onChange={e=>setAge(+e.target.value)} style={{width:"100%",accentColor:LT.accent}}/>
          <div style={{fontSize:10,color:LT.muted,display:"flex",justifyContent:"space-between",marginTop:6}}><span>Cell divisions (mitotic history)</span><b>{div}</b></div>
          <input type="range" min={0} max={100} value={div} onChange={e=>setDiv(+e.target.value)} style={{width:"100%",accentColor:LT.accent}}/>
          <div style={{fontSize:9,color:LT.faint,marginTop:2}}>Toy knob: more division history adds more noise.</div>
          <div style={{fontSize:10,color:LT.muted,margin:"10px 0 4px"}}>Cell type (invented, for illustration)</div>
          <div style={{display:"flex",gap:5,flexWrap:"wrap"}}>{CELLTYPES.map((c,i)=>(<button key={c.name} onClick={()=>setCt(i)} style={lbtn(ct===i)}>{c.name}</button>))}</div>
          <div style={{fontSize:9,color:LT.muted,marginTop:6}}>{C.note}</div>
          <button onClick={()=>setRep(r=>!r)} style={{marginTop:10,width:"100%",padding:"9px 12px",borderRadius:8,border:"none",background:rep?"#fee2e2":"#0f766e",color:rep?"#dc2626":"#fff",cursor:"pointer",fontSize:11,fontWeight:700}}>{rep?"↺ Undo reprogramming pulse":"⚡ Apply partial reprogramming pulse"}</button>
        </div>
        <div style={{...lpanel,padding:14,borderLeft:"3px solid #d97706"}}>
          <div style={{fontSize:11,fontWeight:700,color:"#d97706",marginBottom:4}}>What this does and doesn't show</div>
          <div style={{fontSize:10,color:LT.muted,lineHeight:1.7}}>Switch cell types and watch: the apparent age drops the same each time, but identity recovery does not. That is the point of a Nov 2026 preprint — a younger clock is not the same as a healthier cell. The numbers here are invented to make that visible; the hypothesis itself is unproven in humans.</div>
        </div>
      </div>
    </div>
  );
}


const CELL=48;

function App(){
  const [seedInput,setSeedInput]=useState("");
  const [universe,setUniverse]=useState(()=>generateUniverse(randomSeedName()));
  const [running,setRunning]=useState(false);
  const [speed,setSpeed]=useState(2);
  const [count,setCount]=useState(900);
  const [tab,setTab]=useState("cosmos");
  const [trails,setTrails]=useState(true);
  const [showBonds,setShowBonds]=useState(true);
  const [gallery,setGallery]=useState([]);

  const psRef=useRef([]); const tickRef=useRef(0);
  const cvRef=useRef(null); const rafRef=useRef(null); const specRef=useRef(null);
  const [,rr]=useState(0); const rerender=()=>rr(x=>x+1);
  const [obs,setObs]=useState({clusters:0,bonds:0,avgSpeed:0,largest:0,entropy:0});

  const W=620,H=430;

  const genesis=useCallback((u)=>{
    psRef.current=seedParticles(u,W,H,count);
    tickRef.current=0;
    setObs({clusters:0,bonds:0,avgSpeed:0,largest:0,entropy:0});
    rerender();
  },[count]);

  useEffect(()=>{ genesis(universe); },[universe,genesis]);

  const newUniverse=(str)=>{
    const s=(str&&str.trim())?str.trim():randomSeedName();
    const u=generateUniverse(s);
    setUniverse(u);
    setGallery(g=>[{name:u.name,seed:s,traits:u.traits.slice(0,2),hab:u.habitability,le:generateBiology(u).le20},...g.filter(x=>x.seed!==s)].slice(0,12));
    setRunning(true);
  };

  // ── PHYSICS STEP: every universe runs the same engine, different constants ──
  const step=useCallback(()=>{
    const U=universe, D=U.dims, M=U.M, EL=U.elements;
    const ps=psRef.current;
    // spatial grid
    const grid={};
    for(const p of ps){ const k=((p.x/CELL)|0)+","+((p.y/CELL)|0); (grid[k]=grid[k]||[]).push(p); }
    let bondCount=0;
    for(const p of ps){
      const me=EL[p.e]; if(!me)continue;
      p.bonds=0;
      const gx=(p.x/CELL)|0, gy=(p.y/CELL)|0;
      let fx=0, fy=0;
      for(let dx=-1;dx<=1;dx++)for(let dy=-1;dy<=1;dy++){
        const cell=grid[(gx+dx)+","+(gy+dy)]; if(!cell)continue;
        for(const q of cell){
          if(q===p)continue;
          let ddx=q.x-p.x, ddy=q.y-p.y;
          const d2=ddx*ddx+ddy*ddy;
          if(d2<1e-4||d2>D.bondRange*D.bondRange)continue;
          const d=Math.sqrt(d2);
          const aff=M[p.e][q.e];
          // core repulsion keeps matter from collapsing to a point
          const core=(d<7)? -(7-d)*0.5 : 0;
          const f=(aff*D.bondStrength*(1-d/D.bondRange))+core;
          fx+=(ddx/d)*f; fy+=(ddy/d)*f;
          if(aff>0.25&&d<D.bondRange*0.5){ p.bonds++; bondCount++; }
          // chirality: a sideways force gives the universe handedness
          fx+= (-ddy/d)*f*0.16*D.chirality;
          fy+= (ddx/d)*f*0.16*D.chirality;
        }
      }
      // gravity (can be negative), thermal noise, expansion drift
      fy+=D.gravity;
      fx+=(Math.random()-0.5)*D.thermal;
      fy+=(Math.random()-0.5)*D.thermal;
      const cx=W/2, cy=H/2;
      fx+=((p.x-cx)/W)*D.expansion; fy+=((p.y-cy)/H)*D.expansion;

      p.vx=(p.vx+fx/me.mass)*D.viscosity;
      p.vy=(p.vy+fy/me.mass)*D.viscosity;
      const sp=Math.hypot(p.vx,p.vy);
      if(sp>D.lightSpeed){ p.vx=p.vx/sp*D.lightSpeed; p.vy=p.vy/sp*D.lightSpeed; }
      p.x+=p.vx; p.y+=p.vy;
      // toroidal space
      if(p.x<0)p.x+=W; if(p.x>=W)p.x-=W; if(p.y<0)p.y+=H; if(p.y>=H)p.y-=H;
      p.age++;
      // FUSION: bonded, reactive particles can transmute
      if(D.fusion>0.4 && p.bonds>2 && Math.random()<0.0006*D.fusion*me.reactivity){
        p.e=(p.e+1)%EL.length;
      }
      // DECAY
      if(D.decay<1 && Math.random()>D.decay){ p.e=(p.e+EL.length-1)%EL.length; }
    }
    tickRef.current++;

    if(tickRef.current%12===0){
      // observables: cluster count via grid occupancy, entropy over elements
      const occ={}; let speedSum=0;
      const ec=new Array(EL.length).fill(0);
      for(const p of ps){ const k=((p.x/28)|0)+","+((p.y/28)|0); occ[k]=(occ[k]||0)+1; speedSum+=Math.hypot(p.vx,p.vy); ec[p.e]++; }
      const cells=Object.values(occ);
      const clusters=cells.filter(c=>c>=3).length;
      const largest=cells.length?Math.max(...cells):0;
      let ent=0; const tot=ps.length||1;
      for(const c of ec){ if(c>0){ const pr=c/tot; ent-=pr*Math.log2(pr); } }
      setObs({clusters,bonds:bondCount,avgSpeed:ps.length?speedSum/ps.length:0,largest,entropy:ent});
    }
  },[universe]);

  useEffect(()=>{ if(!running)return; let a=true;
    const loop=()=>{ if(!a)return; for(let i=0;i<speed;i++)step(); draw(); rafRef.current=requestAnimationFrame(loop); };
    rafRef.current=requestAnimationFrame(loop);
    return()=>{a=false;cancelAnimationFrame(rafRef.current);};
  },[running,speed,step]);
  useEffect(()=>{ draw(); drawSpectrum(); });

  function draw(){
    const cv=cvRef.current; if(!cv)return; const ctx=cv.getContext("2d");
    if(trails){ ctx.fillStyle="rgba(3,5,12,0.18)"; ctx.fillRect(0,0,W,H); }
    else { ctx.fillStyle="#03050c"; ctx.fillRect(0,0,W,H); }
    const U=universe, EL=U.elements, ps=psRef.current;
    // bonds
    if(showBonds){
      const grid={};
      for(const p of ps){ const k=((p.x/CELL)|0)+","+((p.y/CELL)|0); (grid[k]=grid[k]||[]).push(p); }
      ctx.lineWidth=0.6;
      for(const p of ps){
        const gx=(p.x/CELL)|0, gy=(p.y/CELL)|0;
        for(let dx=0;dx<=1;dx++)for(let dy=(dx===0?0:-1);dy<=1;dy++){
          const cell=grid[(gx+dx)+","+(gy+dy)]; if(!cell)continue;
          for(const q of cell){
            if(q===p)continue;
            const d=Math.hypot(q.x-p.x,q.y-p.y);
            if(d<U.dims.bondRange*0.45 && U.M[p.e][q.e]>0.3){
              const e=EL[p.e];
              ctx.strokeStyle=`hsla(${e.hue},70%,60%,${0.16*(1-d/(U.dims.bondRange*0.45))})`;
              ctx.beginPath(); ctx.moveTo(p.x,p.y); ctx.lineTo(q.x,q.y); ctx.stroke();
            }
          }
        }
      }
    }
    for(const p of ps){
      const e=EL[p.e]; if(!e)continue;
      const r=1.4+e.mass*0.9+Math.min(2,p.bonds*0.25);
      const lum=44+Math.min(34,p.bonds*7);
      ctx.beginPath(); ctx.arc(p.x,p.y,r,0,6.283);
      ctx.fillStyle=`hsl(${e.hue},78%,${lum}%)`;
      ctx.fill();
      if(p.bonds>3){ ctx.beginPath(); ctx.arc(p.x,p.y,r+2.4,0,6.283); ctx.strokeStyle=`hsla(${e.hue},80%,66%,0.30)`; ctx.lineWidth=0.8; ctx.stroke(); }
    }
    ctx.font="10px monospace"; ctx.fillStyle="rgba(148,163,184,0.75)"; ctx.textAlign="left";
    ctx.fillText(`${universe.name}   t=${tickRef.current}`,8,H-9);
  }

  function drawSpectrum(){
    const cv=specRef.current; if(!cv)return; const ctx=cv.getContext("2d");
    const cw=cv.width, ch=cv.height;
    ctx.fillStyle="#0b1220"; ctx.fillRect(0,0,cw,ch);
    const EL=universe.elements, ps=psRef.current;
    const counts=new Array(EL.length).fill(0);
    for(const p of ps)counts[p.e]++;
    const mx=Math.max(1,...counts);
    const bw=cw/EL.length;
    EL.forEach((e,i)=>{
      const h=(counts[i]/mx)*(ch-22);
      ctx.fillStyle=`hsl(${e.hue},78%,55%)`;
      ctx.fillRect(i*bw+3,ch-14-h,bw-6,h);
      ctx.fillStyle="#94a3b8"; ctx.font="9px monospace"; ctx.textAlign="center";
      ctx.fillText(e.glyph,i*bw+bw/2,ch-4);
    });
  }

  const T={text:"#0f172a",muted:"#64748b",faint:"#94a3b8",accent:"#6366f1",border:"#e5e9f0"};
  const panel={background:"#fff",borderRadius:12,border:`1px solid ${T.border}`,boxShadow:"0 1px 3px rgba(15,23,42,0.05)"};
  const btn=(a,c=T.accent)=>({padding:"7px 12px",borderRadius:7,border:`1.5px solid ${a?c:T.border}`,background:a?c+"14":"#fff",color:a?c:T.muted,cursor:"pointer",fontSize:10,fontWeight:600});
  const U=universe;
  const bio=useMemo(()=>generateBiology(universe),[universe]);

  return(
    <div style={{minHeight:"100vh",background:"#eef2f6",color:T.text,fontFamily:"'DM Sans',system-ui,sans-serif",padding:16,boxSizing:"border-box"}}>
      <div style={{textAlign:"center",marginBottom:12}}>
        <div style={{fontSize:10,letterSpacing:6,color:T.faint,fontFamily:"monospace"}}>PROJECT IMMORTALIS · v6</div>
        <h1 style={{margin:"4px 0 0",fontSize:"clamp(20px,3vw,30px)",fontWeight:800,letterSpacing:-0.5}}>Observable Universe Generator</h1>
        <p style={{color:T.muted,fontSize:12,margin:"4px 0 0"}}>Every seed builds a different cosmos — its own constants, chemistry, and emergent structure. Same seed, same universe, forever.</p>
      </div>

      <div style={{display:"flex",gap:6,justifyContent:"center",marginBottom:12,flexWrap:"wrap"}}>
        {[["cosmos","🌌 Cosmos"],["longevity","🧬 Longevity"],["laws","⚖ Laws"],["gallery","🗂 Multiverse"],["about","📖 How"]].map(([id,l])=>(
          <button key={id} onClick={()=>setTab(id)} style={btn(tab===id)}>{l}</button>))}
      </div>

      {tab==="cosmos"&&(
        <div style={{display:"flex",gap:14,flexWrap:"wrap",justifyContent:"center"}}>
          <div style={{flex:"1 1 620px",maxWidth:660}}>
            <div style={{...panel,padding:6}}>
              <canvas ref={cvRef} width={W} height={H} style={{width:"100%",borderRadius:8,display:"block",background:"#03050c"}}/>
            </div>
            <div style={{display:"flex",gap:8,marginTop:10,flexWrap:"wrap",alignItems:"center"}}>
              <button onClick={()=>setRunning(r=>!r)} style={{padding:"9px 18px",borderRadius:8,border:"none",background:running?"#fee2e2":"#6366f1",color:running?"#dc2626":"#fff",cursor:"pointer",fontSize:11,fontWeight:700}}>{running?"⬛ Pause":"▶ Run Universe"}</button>
              <button onClick={()=>newUniverse(null)} style={{padding:"9px 16px",borderRadius:8,border:"none",background:"#0f172a",color:"#fff",cursor:"pointer",fontSize:11,fontWeight:700}}>✨ New Universe</button>
              <button onClick={()=>genesis(universe)} style={{padding:"7px 12px",borderRadius:7,border:`1px solid ${T.border}`,background:"#fff",color:T.muted,cursor:"pointer",fontSize:10}}>↺ Re-run Big Bang</button>
              <div style={{display:"flex",gap:4,alignItems:"center",fontSize:10,color:T.muted}}>Speed:{[1,2,4,8].map(s=>(<button key={s} onClick={()=>setSpeed(s)} style={btn(speed===s)}>{s}x</button>))}</div>
            </div>

            <div style={{marginTop:10,...panel,padding:"10px 14px",display:"flex",gap:10,alignItems:"center",flexWrap:"wrap"}}>
              <span style={{fontSize:10,color:T.muted,fontWeight:600}}>Seed</span>
              <input value={seedInput} onChange={e=>setSeedInput(e.target.value)} placeholder={U.name}
                style={{flex:"1 1 160px",padding:"7px 10px",borderRadius:7,border:`1px solid ${T.border}`,fontSize:11,fontFamily:"monospace"}}/>
              <button onClick={()=>newUniverse(seedInput)} style={{padding:"7px 12px",borderRadius:7,border:"none",background:T.accent,color:"#fff",cursor:"pointer",fontSize:10,fontWeight:700}}>Visit</button>
              <button onClick={()=>{navigator.clipboard&&navigator.clipboard.writeText(U.seedStr);}} style={{padding:"7px 12px",borderRadius:7,border:`1px solid ${T.border}`,background:"#fff",color:T.muted,cursor:"pointer",fontSize:10}}>⧉ Copy this seed</button>
              <label style={{display:"flex",gap:5,alignItems:"center",fontSize:10,color:T.muted,cursor:"pointer"}}><input type="checkbox" checked={trails} onChange={e=>setTrails(e.target.checked)}/>Trails</label>
              <label style={{display:"flex",gap:5,alignItems:"center",fontSize:10,color:T.muted,cursor:"pointer"}}><input type="checkbox" checked={showBonds} onChange={e=>setShowBonds(e.target.checked)}/>Bonds</label>
            </div>

            <div style={{display:"flex",gap:8,marginTop:10,flexWrap:"wrap"}}>
              {[["Structures",obs.clusters,"#6366f1"],["Bonds",obs.bonds,"#0891b2"],["Densest",obs.largest,"#f59e0b"],["Avg speed",obs.avgSpeed.toFixed(2),"#22c55e"],["Elem. entropy",obs.entropy.toFixed(2),"#a78bfa"],["Habitability",(U.habitability*100).toFixed(0)+"%",U.habitability>0.5?"#16a34a":U.habitability>0.2?"#ca8a04":"#dc2626"]]
                .map(([l,v,c])=>(<div key={l} style={{...panel,padding:"6px 11px",fontSize:10}}><div style={{color:T.faint}}>{l}</div><div style={{color:c,fontSize:15,fontWeight:800}}>{v}</div></div>))}
            </div>
          </div>

          <div style={{flex:"1 1 250px",maxWidth:300,display:"flex",flexDirection:"column",gap:10}}>
            <div style={{...panel,padding:14}}>
              <div style={{fontSize:10,letterSpacing:2,color:T.faint,fontWeight:600}}>UNIVERSE</div>
              <div style={{fontSize:20,fontWeight:800,letterSpacing:-0.5,margin:"2px 0 6px"}}>{U.name}</div>
              <div style={{display:"flex",gap:4,flexWrap:"wrap",marginBottom:10}}>
                {U.traits.map(t=>(<span key={t} style={{fontSize:9,padding:"3px 7px",borderRadius:20,background:"#eef2ff",color:"#4f46e5",fontWeight:600}}>{t}</span>))}
              </div>
              <div style={{fontSize:10,color:T.muted,lineHeight:1.7}}>
                {U.elements.length} elements · {U.symmetric?"symmetric":"asymmetric"} interaction laws · {U.dims.chirality>0?"right":"left"}-handed
              </div>
            </div>

            <div style={{...panel,padding:12,cursor:"pointer",borderLeft:"3px solid #0f766e"}} onClick={()=>setTab("longevity")}>
              <div style={{fontSize:10,letterSpacing:2,color:T.faint,marginBottom:6,fontWeight:600}}>NATIVE LIFESPAN</div>
              <div style={{display:"flex",gap:10,alignItems:"baseline"}}>
                <span style={{fontSize:20,fontWeight:800,color:"#0f766e"}}>{bio.le20.toFixed(0)}</span>
                <span style={{fontSize:10,color:T.muted}}>yrs life expectancy at 20 · ageing doubles mortality every {bio.doubling.toFixed(1)} yrs</span>
              </div>
              <div style={{fontSize:9,color:T.faint,marginTop:4}}>Open the Longevity Lab →</div>
            </div>

            <div style={{...panel,padding:12}}>
              <div style={{fontSize:10,letterSpacing:2,color:T.faint,marginBottom:8,fontWeight:600}}>ELEMENT ABUNDANCE</div>
              <canvas ref={specRef} width={260} height={90} style={{width:"100%",borderRadius:8,display:"block"}}/>
            </div>

            <div style={{...panel,padding:12}}>
              <div style={{fontSize:10,letterSpacing:2,color:T.faint,marginBottom:8,fontWeight:600}}>PARTICLES</div>
              <input type="range" min={200} max={2200} step={100} value={count} onChange={e=>setCount(+e.target.value)} style={{width:"100%",accentColor:T.accent}}/>
              <div style={{display:"flex",justifyContent:"space-between",fontSize:10,color:T.muted}}><span>{count}</span><button onClick={()=>genesis(universe)} style={{padding:"3px 8px",borderRadius:6,border:`1px solid ${T.border}`,background:"#fff",color:T.muted,cursor:"pointer",fontSize:9}}>apply</button></div>
            </div>
          </div>
        </div>
      )}

      {tab==="longevity"&&<LongevityLab U={universe}/>}

      {tab==="laws"&&(
        <div style={{maxWidth:720,margin:"0 auto"}}>
          <div style={{...panel,padding:16,marginBottom:10}}>
            <div style={{fontSize:14,fontWeight:800,marginBottom:2}}>Physical constants of {U.name}</div>
            <div style={{fontSize:11,color:T.muted,marginBottom:12}}>These were derived from the seed. Another seed gives another physics.</div>
            {Object.entries(U.dims).map(([k,v])=>(
              <div key={k} style={{display:"flex",alignItems:"center",gap:10,marginBottom:6}}>
                <div style={{width:110,fontSize:10,color:T.muted}}>{k}</div>
                <div style={{flex:1,height:8,background:"#f1f5f9",borderRadius:4,overflow:"hidden",position:"relative"}}>
                  <div style={{position:"absolute",left:`${Math.max(0,Math.min(100,((v-(-1))/(2))*100))}%`,top:0,width:4,height:"100%",background:T.accent}}/>
                </div>
                <div style={{width:64,textAlign:"right",fontSize:10,fontFamily:"monospace"}}>{typeof v==="number"?v.toFixed(4):String(v)}</div>
              </div>))}
          </div>
          <div style={{...panel,padding:16}}>
            <div style={{fontSize:13,fontWeight:700,marginBottom:8}}>Interaction matrix (chemistry)</div>
            <div style={{fontSize:10,color:T.muted,marginBottom:10}}>Row attracts (+, blue) or repels (−, red) column. Asymmetry means A can chase B while B flees A — impossible in our physics, ordinary here.</div>
            <div style={{overflowX:"auto"}}>
              <table style={{borderCollapse:"collapse",fontSize:10}}>
                <tbody>
                  <tr><td></td>{U.elements.map(e=>(<td key={e.id} style={{padding:4,textAlign:"center",color:`hsl(${e.hue},70%,45%)`,fontWeight:700}}>{e.glyph}</td>))}</tr>
                  {U.elements.map((e,i)=>(
                    <tr key={e.id}>
                      <td style={{padding:4,color:`hsl(${e.hue},70%,45%)`,fontWeight:700}}>{e.glyph}</td>
                      {U.elements.map((_,j)=>{ const v=U.M[i][j]; const c=v>=0?`rgba(59,130,246,${Math.abs(v)})`:`rgba(239,68,68,${Math.abs(v)})`;
                        return <td key={j} style={{padding:0}}><div style={{width:30,height:24,background:c,display:"flex",alignItems:"center",justifyContent:"center",color:Math.abs(v)>0.55?"#fff":"#334155",fontSize:8,fontFamily:"monospace"}}>{v.toFixed(1)}</div></td>; })}
                    </tr>))}
                </tbody>
              </table>
            </div>
          </div>
        </div>
      )}

      {tab==="gallery"&&(
        <div style={{maxWidth:760,margin:"0 auto"}}>
          <div style={{...panel,padding:16}}>
            <div style={{fontSize:13,fontWeight:700,marginBottom:4}}>Universes you've visited</div>
            <div style={{fontSize:11,color:T.muted,marginBottom:12}}>Every one is permanent — paste its seed anywhere, on any machine, and the identical universe regenerates.</div>
            {gallery.length===0&&<div style={{fontSize:11,color:T.faint}}>Generate a few universes and they'll collect here.</div>}
            <div style={{display:"flex",gap:8,flexWrap:"wrap"}}>
              {gallery.map(g=>(
                <div key={g.seed} onClick={()=>newUniverse(g.seed)} style={{cursor:"pointer",padding:12,borderRadius:10,border:`1px solid ${T.border}`,background:"#f8fafc",width:170}}>
                  <div style={{fontSize:12,fontWeight:800}}>{g.name}</div>
                  <div style={{fontSize:9,color:T.faint,fontFamily:"monospace",marginBottom:6}}>{g.seed}</div>
                  <div style={{display:"flex",gap:3,flexWrap:"wrap"}}>{g.traits.map(t=>(<span key={t} style={{fontSize:8,padding:"2px 5px",borderRadius:20,background:"#eef2ff",color:"#4f46e5"}}>{t}</span>))}</div>
                  <div style={{fontSize:9,color:g.hab>0.5?"#16a34a":"#ca8a04",marginTop:6}}>habitability {(g.hab*100).toFixed(0)}%{g.le!=null&&<> · life exp. {g.le.toFixed(0)}</>}</div>
                </div>))}
            </div>
          </div>
        </div>
      )}

      {tab==="about"&&(
        <div style={{maxWidth:720,margin:"0 auto",display:"flex",flexDirection:"column",gap:10}}>
          {[
            ["#6366f1","One seed, one universe","A seed string is hashed into a deterministic random stream, and that stream fixes everything: gravity (which can be repulsive), viscosity, thermal noise, bond strength and range, chirality, decay, fusion, expansion, the number of elements, their masses and colours, and the full matrix of who attracts whom. Same seed, same cosmos — on any machine, forever. That's why a universe can be shared as a short code."],
            ["#0891b2","Why not 'every possible image'","A canvas of pure random colour does contain every image that could exist — and that's exactly why it's useless. The space is astronomically dominated by noise; you could run it past the heat death of the universe and see static. Structure comes from constraint. This generator varies the LAWS instead of the pixels, so each run is a coherent world rather than a lottery ticket."],
            ["#f59e0b","What actually emerges","Nothing here is hand-drawn. Filaments, cells, orbiting pairs, crystalline lattices, gas clouds and collapsing cores all fall out of the constants. Asymmetric interaction matrices are the interesting ones — when A chases B but B flees A, you get chase-loops and self-propelling structures that can't exist under Newtonian symmetry. The habitability readout is a rough guess at whether matter can hold together long enough for anything complex to happen."],
            ["#0f766e","The Longevity Lab (v6)","Every universe also gets its own ageing biology, derived from the seed. The lab lets you stack interventions — each tagged by how strong its real evidence is (proven in humans, early human trial, veterinary trial, animal-only, speculative) — and watch a seeded cohort of 2,500 people live or die. Animal results are discounted before they count, and you control the discount with the optimism slider. The Escape-velocity tab shows the race between ageing and medical progress; the Brain ladder shows how far mind-emulation has really climbed; the Epigenetic-noise tab dramatises the information theory of ageing; the Research log lists dated, sourced findings from 2025–2026."],
            ["#8b5cf6","Lineage","Procedural generation from seeds (No Man's Sky, roguelikes), particle-life systems, Lenia (Chan 2019) and Conway's Life. The common ancestor is Ulam and von Neumann's insight that simple local rules generate unbounded structure."],
          ].map(([c,t,b])=>(
            <div key={t} style={{...panel,padding:14,borderLeft:`3px solid ${c}`}}>
              <div style={{fontSize:12,color:c,fontWeight:700,marginBottom:5}}>{t}</div>
              <div style={{fontSize:11,color:T.muted,lineHeight:1.7}}>{b}</div>
            </div>))}
          <div style={{...panel,padding:14,background:"#fef2f2",borderLeft:"3px solid #ef4444"}}>
            <div style={{fontSize:12,color:"#dc2626",fontWeight:700,marginBottom:5}}>⚠ Honest note</div>
            <div style={{fontSize:11,color:T.muted,lineHeight:1.75}}>This is invented physics, not a physics simulation. The constants don't correspond to real ones, there's no relativity, quantum mechanics or thermodynamic bookkeeping, and "habitability" is a heuristic I made up, not a scientific measure. What IS real is the principle being demonstrated: deterministic seeds plus simple local interaction rules produce unbounded, genuinely unpredictable structure. That's the same principle behind artificial life — and it's why nobody can tell you what a seed looks like without running it.<br/><br/><b>Longevity Lab:</b> the evidence tags, cited results and research log are real; the survival arithmetic is a toy Gompertz-style model, the physics-to-biology mapping is invented, and every effect size is my assumption, discounted by evidence tier. It cannot tell you how long anyone will live. No treatment has been shown to raise the maximum human lifespan (the record is still Jeanne Calment's 122 years), and nothing here is medical advice.</div>
          </div>
        </div>
      )}

      <style>{`*{box-sizing:border-box;} button{font-family:inherit;} input{font-family:inherit;} ::-webkit-scrollbar{width:5px;height:5px;} ::-webkit-scrollbar-thumb{background:#cbd5e1;border-radius:3px;}`}</style>
    </div>
  );
}

export default App;
