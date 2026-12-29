// Stills and clip from helium.html through headless Edge. Usage: node shoot.mjs stills | clip
import {spawn} from 'node:child_process';import fs from 'node:fs';import path from 'node:path';import os from 'node:os';import {fileURLToPath,pathToFileURL} from 'node:url';
const here=path.dirname(fileURLToPath(import.meta.url)),mode=process.argv[2]||'stills',out=path.join(here,mode==='clip'?'frames':'stills');fs.mkdirSync(out,{recursive:true});
const prof=fs.mkdtempSync(path.join(os.tmpdir(),'helium-')),[W,H]=mode==='clip'?[1280,720]:[1920,1080];
const p=spawn('C:/Program Files (x86)/Microsoft/Edge/Application/msedge.exe',['--headless=new','--remote-debugging-port=0','--user-data-dir='+prof,'--no-first-run','--hide-scrollbars',`--window-size=${W},${H}`,'about:blank'],{stdio:['ignore','ignore','pipe']});
const url=await new Promise(r=>{let s='';p.stderr.on('data',d=>{s+=d;const m=s.match(/ws:\/\/\S+/);if(m)r(m[0])})});
const ws=new WebSocket(url);await new Promise(r=>ws.onopen=r);let id=0,sid;const wait=new Map();ws.onmessage=e=>{const m=JSON.parse(e.data);if(m.id&&wait.has(m.id)){wait.get(m.id)(m);wait.delete(m.id)}else if(m.method==='Runtime.exceptionThrown')console.log('PAGE ERROR',m.params.exceptionDetails.exception?.description||m.params.exceptionDetails.text)};
const cdp=(method,params={})=>new Promise(r=>{wait.set(++id,r);ws.send(JSON.stringify({id,method,params,...(sid?{sessionId:sid}:{})}))});
const {result:{targetId}}=await cdp('Target.createTarget',{url:'about:blank'});sid=(await cdp('Target.attachToTarget',{targetId,flatten:true})).result.sessionId;
await cdp('Runtime.enable');await cdp('Page.enable');await cdp('Emulation.setDeviceMetricsOverride',{width:W,height:H,deviceScaleFactor:1,mobile:false});
await cdp('Page.navigate',{url:pathToFileURL(path.join(here,'helium.html')).href});
const ev=async x=>{const r=(await cdp('Runtime.evaluate',{expression:x,returnByValue:true,awaitPromise:true})).result;if(r.exceptionDetails)console.log('EVAL ERROR',r.exceptionDetails.exception?.description);return r.result?.value};
for(let i=0;i<60&&!(await ev('!!window.helium'));i++)await new Promise(r=>setTimeout(r,250));
await ev(`document.fonts.ready.then(()=>1)`);
const snap=async(f,jpg)=>{const r=await cdp('Page.captureScreenshot',jpg?{format:'jpeg',quality:94}:{format:'png'});fs.writeFileSync(path.join(out,f),Buffer.from(r.result.data,'base64'))};
const base={play:false,flow:true,cut:false,path:true,names:true};
if(mode==='check'){// press every control and drag the time slider
 const id=['runs-1','shows-0','shows-1','shows-2','shows-3','shows-0','views-1','views-2','views-0','speeds-3','speeds-1','play','play','runs-0'];
 for(const b of id){await ev(`document.getElementById('${b}').click()`);await new Promise(r=>setTimeout(r,120))}
 await ev(`{const e=document.getElementById('scrub');e.value=990;e.dispatchEvent(new Event('input',{bubbles:true}))}`);await new Promise(r=>setTimeout(r,300));
 console.log(await ev(`JSON.stringify({...helium.S,now:document.getElementById('now').textContent,pressed:[...document.querySelectorAll('[aria-pressed=true]')].map(b=>b.textContent),sideways:document.documentElement.scrollWidth-innerWidth})`));
 const t=await ev('new Promise(r=>{let n=0,a=performance.now();const f=()=>{if(++n<60)requestAnimationFrame(f);else r(Math.round(60000/(performance.now()-a)))};f()})');console.log('frames a second',t)}
else if(mode==='page'){for(const [n,w,h]of[['wide',1280,1500],['phone',400,1700]]){await cdp('Emulation.setDeviceMetricsOverride',{width:w,height:h,deviceScaleFactor:1,mobile:false});await new Promise(r=>setTimeout(r,900));await snap(`page_${n}.png`)}}
else{await ev(`{const s=document.createElement('style');s.textContent='#stage{height:100vh;max-height:none;min-height:0}#now,h1{display:none}.wrap,section{display:none}';document.head.append(s)}`);await new Promise(r=>setTimeout(r,500));
 if(mode==='stills'){const L=[['1_helium',{run:0,t:620,az:-.95,el:.3,dist:12.5}],['2_cutaway',{run:0,t:640,az:0,el:.03,dist:13,cut:true}],['3_from_above',{run:0,t:900,az:.4,el:1.35,dist:9.5}],['4_with_electrons',{run:1,t:470,az:-.6,el:.22,dist:13}],['5_opening',{run:0,t:9400,az:-.95,el:.25,dist:15}]];
  for(const[n,s]of L){await ev(`helium.shot(${JSON.stringify({...base,...s})},120)`);await snap(n+'.png');console.log(n)}}
 else{// 30 frames a second: 20 s turning at normal speed, 8 s of cutaway, 8 s from above, 10 s electrons
  const fps=30,seg=[[20,u=>({run:0,t:300+480*u,az:-.95+1.5*u,el:.3-.1*Math.sin(u*3.14),dist:11.5-1.5*Math.sin(u*3.14)}),.8],[9,u=>({run:0,t:780+216*u,az:.55,el:.12,dist:10.5,cut:true}),.8],[9,u=>({run:0,t:996+432*u,az:.55,el:.3+1.05*Math.min(1,u*2.2),dist:10.5}),.8],[12,u=>({run:1,t:250+288*u,az:-.6+.7*u,el:.22,dist:11.5}),.8]];let f=0;
  for(const[len,fn,dt]of seg)for(let i=0;i<len*fps;i++){await ev(`helium.shot(${JSON.stringify({...base,...fn(i/(len*fps)),dt})},${i?0:120})`);await snap(String(f++).padStart(5,'0')+'.jpg',true)}console.log(f,'frames')}}
await cdp('Browser.close').catch(()=>{});ws.close();p.kill();
