"use strict";
/* Invoked by qa.py. Browser profiles and downloads stay in Playwright's
   temporary context. The optional screenshot directory is supplied by the caller. */
const assert=require("node:assert/strict");
const fs=require("node:fs");
const path=require("node:path");
const {pathToFileURL}=require("node:url");
const {chromium}=require("playwright");
const reference=JSON.parse(fs.readFileSync(0,"utf8"));
const channel=process.argv[2]||"chrome", shots=process.argv[3];
const source=fs.existsSync(path.join(__dirname,"index.html"))
  ?path.join(__dirname,"index.html"):path.join(__dirname,"..","docs","index.html");
const html=fs.readFileSync(source);
const url=pathToFileURL(source).href;
// Playwright serves this reserved address entirely from memory. The browser
// context is offline and no HTTP server or real remote page is involved.
const virtual="https://offline.invalid/kerr-newman-love-numbers/";
const issues=[],requests=[],checks={};
const open=async(browser,opts={})=>{
  const context=await browser.newContext({offline:true,acceptDownloads:true,locale:"en-CA",
    viewport:{width:1366,height:850},...opts});
  await context.route("https://offline.invalid/**",route=>{
    const u=new URL(route.request().url());
    if([virtual,virtual+"index.html"].includes(u.origin+u.pathname)){
      return route.fulfill({status:200,contentType:"text/html; charset=utf-8",body:html});
    }
    return route.abort();
  });
  context.on("request",req=>{
    // Edge opens its internal downloads panel for an explicit CSV export.
    // Reject all external traffic, plus any unexpected file dependencies.
    const target=new URL(req.url());
    if(target.protocol==="edge:"&&["downloads-hub","fileicon","resources"].includes(target.hostname))return;
    if(target.protocol==="file:"&&target.pathname===new URL(url).pathname)return;
    if([virtual,virtual+"index.html"].includes(target.origin+target.pathname))return;
    if(!["blob:","data:"].includes(target.protocol))requests.push(target.protocol+"//"+target.hostname);
  });
  const page=await context.newPage();
  page.on("pageerror",e=>issues.push(e.stack||e.message));
  page.on("console",msg=>{if(msg.type()==="error")issues.push(msg.text())});
  page.setDefaultTimeout(6000);
  return page;
};
const shot=async(p,name)=>{
  if(!shots)return;
  await p.screenshot({path:path.join(shots,name+".png"),fullPage:true});
};
const click=(p,id)=>p.locator("#"+id).click();
const read=(p,id)=>p.locator("#"+id).innerText();
const set=(p,id,v)=>p.locator("#"+id).evaluate((el,v)=>{
  el.value=v;el.dispatchEvent(new Event("input",{bubbles:true}));
},v);
const settle=p=>p.evaluate(()=>new Promise(done=>requestAnimationFrame(()=>requestAnimationFrame(()=>done()))));

async function numerical(page) {
  const report=await page.evaluate(data=>{
    const F=window.TidalFigure;
    const results={kerrCircles:0,kerrPoints:0,criticalNodes:0,realMatrices:0};
    const error={};
    function near(group,a,b,tol=2e-10){
      if(a===null||b===null){
        if(a!==b)throw Error(group+" expected "+b+" got "+a);
        return;
      }
      const diff=Math.abs(a-b)/Math.max(1,Math.abs(b));
      if(!(diff<=tol))throw Error(group+" expected "+b+" got "+a+" discrepancy "+diff);
      error[group]=Math.max(error[group]||0,diff);
    }
    for(const entry of data.kerr){
      const chi=entry.critical?F.star:entry.chi;
      const lim=F.kerr(chi,0);
      near("r_real",lim.real,entry.real); near("r_imag",lim.imag,entry.imag);
      const r=["real","imag"].includes(entry.branch)?lim[entry.branch]:entry.r;
      const K=F.kerr(chi,r);
      near("winding",K.W,entry.wind,0);results.kerrCircles++;
      for(const [deg,x,y,kx,ky,shift]of entry.angles){
        const a=F.at(K,deg);
        near("f_over_r",a.x,x);near("f_over_r",a.y,y);
        near("k_over_r",16*K.T*a.x/51975,kx);
        near("k_over_r",16*K.T*a.y/51975,ky);
        near("unwrapped_peak_shift",a.shift,shift,2e-8);
        if(a.mag>K.max*(1+1e-12))throw Error("Analytic scan maximum is too small");
        if(a.peak!==null){
          const phase=3*a.peak*Math.PI/180;
          near("lobe_maximum",a.x*Math.cos(phase)-a.y*Math.sin(phase),a.mag);
        }
        results.kerrPoints++;
      }
    }
    for(const test of data.charged){
      const n=F.node(test.q,test.rho);
      for(let key of ["s","chi","g","e"])near("KN_node",n[key],test[key],1e-11);
      for(const sample of test.matrices){
        const m=F.matrix(test.q,test.rho,sample.at_node?n.s:sample.s);
        for(let i=0;i<4;i++)near("KN_physical_matrix",m.normalized[i],sample.matrix[i],1e-11);
        near("axis_ratio",m.ratio,sample.ratio,1e-11);
        if(sample.at_node){
          const [a,b,c,d]=m.normalized;
          near("KN_null",a*n.g+b*n.e,0,1e-11);
          near("KN_null",c*n.g+d*n.e,0,1e-11);
        }
        results.realMatrices++;
      }
      results.criticalNodes++;
    }
    for(let i=0;i<80;i++){
      const q=-.99+1.98*(i%16)/15,rho=-1+2*Math.floor(i/16)/4;
      const n=F.node(q,rho),reverse=F.node(-q,-rho);
      near("charge_reversal",n.s,reverse.s);
      near("charge_reversal",n.g,reverse.g);
      near("charge_reversal",n.e,-reverse.e);
    }
    return {results,error};
  },reference);
  assert.equal(report.results.kerrCircles,reference.kerr.length);
  assert.equal(report.results.criticalNodes,reference.charged.length);
  console.log("Numerical counts",JSON.stringify(report.results));
  console.log("Maximum |difference|/max(1,|reference|)",JSON.stringify(report.error));
}

async function geometry(p,label){
  await settle(p);
  const problems=await p.evaluate(()=>{
    const out=[];
    const root=document.documentElement;
    if(root.scrollWidth>innerWidth+1)out.push("page overflow "+root.scrollWidth+" > "+innerWidth);
    if(/\b(?:NaN|Infinity|undefinedundefined)\b/.test(document.body.innerText))out.push("invalid displayed number");
    if(/\b(?:NaN|Infinity)\b/.test(Array.from(document.querySelectorAll("svg")).map(el=>el.innerHTML).join()))out.push("invalid SVG");
    for(const el of document.querySelectorAll("header,button,input,details,svg,.pane,canvas")){
      if(!el.checkVisibility())continue;
      const b=el.getBoundingClientRect();
      if(b.left<-.5||b.right>innerWidth+.5)out.push((el.id||el.tagName)+" outside page");
      if(el.matches("button,input")&&b.width<20)out.push((el.id||el.tagName)+" too narrow");
    }
    for(const el of document.querySelectorAll("header,#shareLine,.tool,.slide,.flow,.toolbar,.section-switch,.stack,.lang")){
      if(!el.checkVisibility())continue;
      const rects=Array.from(el.children).filter(e=>e.checkVisibility()).map(e=>[e.id||e.className||e.tagName,e.getBoundingClientRect()]);
      for(let i=0;i<rects.length;i++)for(let j=i+1;j<rects.length;j++){
        const [a,r]=rects[i],[b,s]=rects[j];
        if(Math.min(r.right,s.right)-Math.max(r.left,s.left)>2&&
           Math.min(r.bottom,s.bottom)-Math.max(r.top,s.top)>2)out.push(a+" overlaps "+b);
      }
    }
    const cols=document.getElementById("qView").hidden?["field","carpet"]:["heat"];
    for(const id of cols){
      const canvas=document.getElementById(id),c=canvas.getContext("2d");
      const px=c.getImageData(0,0,canvas.width,canvas.height).data;
      let seen=0;
      for(let i=3;i<px.length;i+=112)if(px[i])seen++;
      if(seen<120)out.push("empty canvas "+id);
    }
    return out;
  });
  assert.deepEqual(problems,[],label+" "+JSON.stringify(problems));
  checks.layouts=(checks.layouts||0)+1;
}

async function drag(p,id,start,end){
  const el=p.locator("#"+id);
  await el.scrollIntoViewIfNeeded();
  const b=await el.boundingBox();
  const move=([x,y])=>p.mouse.move(b.x+b.width*x,b.y+b.height*y,{steps:3});
  await move(start);await p.mouse.down();await move(end);await p.mouse.up();
}
async function checkCSV(p,wind){
  const pending=p.waitForEvent("download");
  await click(p,"csv");
  const file=await pending,input=await file.createReadStream();
  let txt="";
  for await(const chunk of input)txt+=chunk.toString("utf8");
  const rows=txt.trim().split(/\r?\n/).map(r=>r.split(","));
  assert.equal(rows.length,362);
  assert.equal(rows[0].length,10);
  assert.ok(rows.every(r=>r.length===10));
  assert.ok(rows.slice(1).every((r,i)=>Number(r[2])===i && r[9]===(wind===null?"":String(wind))));
  if(wind===null)assert.ok(rows.slice(1).every(r=>!r[7]&&!r[8]));
  else assert.equal(Number(rows[361][8]),120*wind);
  await file.delete();
  checks.csv=(checks.csv||0)+1;
}
async function interactions(p){
  assert.equal(await p.locator("html").getAttribute("lang"),"en");
  assert.equal(await read(p,"net"),"+120°");
  await shot(p,"kerr-en");
  await click(p,"lastAngle");assert.match(await read(p,"peakValue"),/\+120\.0/);
  await click(p,"fast");assert.equal(await read(p,"net"),"−120°");
  assert.match(await read(p,"peakValue"),/−120\.0/);
  await shot(p,"kerr-fast");
  await click(p,"firstAngle");await click(p,"next");assert.equal(await read(p,"psiVal"),"15°");
  await click(p,"prev");assert.equal(await read(p,"psiVal"),"0°");
  await p.locator("#psi").press("ArrowRight");assert.equal(await read(p,"psiVal"),"1°");
  await click(p,"critical");assert.equal(await read(p,"net"),"Two zeros");
  await click(p,"firstAngle");assert.match(await read(p,"peakValue"),/Zero response/);
  await click(p,"terms");
  assert.ok(await p.locator("#drivers").isVisible());
  assert.match(await read(p,"termNote"),/equal magnitudes/);
  assert.equal(await read(p,"valueB"),"−"+await read(p,"valueA"));
  await shot(p,"kerr-cancellation");
  await click(p,"terms");
  await set(p,"psi",180);assert.match(await read(p,"peakValue"),/Zero response/);
  await set(p,"psi",90);assert.match(await read(p,"peakValue"),/mod 120/);
  await click(p,"chinese");assert.equal(await read(p,"net"),"两个零点");
  await shot(p,"kerr-critical-zh");
  await click(p,"english");await click(p,"fast");await click(p,"finite");
  assert.equal(await read(p,"net"),"−120°");
  await click(p,"realZero");assert.equal(await read(p,"psiVal"),"0°");
  assert.equal(await read(p,"net"),"Two zeros");
  await set(p,"psi",180);assert.match(await read(p,"peakValue"),/Zero response/);
  await click(p,"next");assert.match(await read(p,"peakValue"),/mod 120/);
  await click(p,"imagZero");assert.equal(await read(p,"psiVal"),"90°");
  assert.match(await read(p,"peakValue"),/Zero response/);
  await set(p,"psi",270);assert.match(await read(p,"peakValue"),/Zero response/);
  await shot(p,"kerr-finite-zero");
  await checkCSV(p,null);
  await click(p,"three");await click(p,"lastAngle");
  assert.match(await read(p,"peakValue"),/\+360\.0/);
  await click(p,"amplitude");await shot(p,"kerr-three");
  await checkCSV(p,3);
  await set(p,"radius",2);assert.equal(await read(p,"net"),"+120°");
  await set(p,"radius",1);assert.equal(await read(p,"net"),"−120°");
  await set(p,"chi",0);assert.equal(await read(p,"net"),"+120°");
  await drag(p,"inputWheel",[.82,.52],[.5,.24]);assert.equal(await read(p,"psiVal"),"102°");
  await drag(p,"track",[.25,.5],[.75,.5]);
  assert.ok(Math.abs(Number(await p.locator("#psi").inputValue())-270)<10);
  await drag(p,"phase",[.35,.65],[.85,.1]);assert.equal(await read(p,"net"),"+360°");
  await click(p,"return");assert.ok(await p.locator("#psi").evaluate(x=>x===document.activeElement));
  await click(p,"resetK");await click(p,"play");
  await p.waitForFunction(()=>+document.getElementById("psi").value>=4&&+document.getElementById("psi").value<25);
  await click(p,"play");assert.equal(await read(p,"playText"),"Resume");
  const angle=Number(await p.locator("#psi").inputValue());
  await p.waitForTimeout(120);assert.equal(Number(await p.locator("#psi").inputValue()),angle);
  await click(p,"play");await p.waitForFunction(a=>+document.getElementById("psi").value>a+1,angle);
  await p.waitForFunction(()=>document.getElementById("playText").textContent==="Scan again",null,{timeout:30000});
  assert.equal(await read(p,"psiVal"),"360°");
  assert.equal(await read(p,"net"),"+120°");
  assert.match(await read(p,"peakValue"),/\+120\.0/);
  checks.completedScan=true;
  await click(p,"resetK");assert.equal(await read(p,"playText"),"Scan once");
  await click(p,"viewCharge");assert.equal(await read(p,"sStar"),"s∗ = 0.581033");
  assert.equal(await read(p,"chiStar"),"χ∗ = 0.569294");
  assert.equal(await read(p,"nullRatio"),"0.4008623");assert.equal(await read(p,"rank"),"1 / 3");
  await shot(p,"charged-example");
  await click(p,"pureG");assert.match(await read(p,"qResponse"),/normalized/);
  await click(p,"pureE");assert.match(await read(p,"qResponse"),/normalized/);
  await set(p,"s",.17);assert.equal(await read(p,"rank"),"2 / 4");
  await click(p,"both");assert.equal(await read(p,"rank"),"1 / 3");
  await click(p,"reverse");assert.equal(await read(p,"nullRatio"),"−0.4008623");
  await click(p,"neutral");assert.equal(await read(p,"nullRatio"),"0.0000000");
  assert.equal(await read(p,"sStar"),"s∗ = 0.559329");
  await drag(p,"mixWheel",[.81,.5],[.5,.20]);assert.equal(await read(p,"angleVal"),"90°");
  await drag(p,"threshold",[.53,.41],[.91,.22]);
  assert.notEqual(await read(p,"qVal"),"0.00");
  await click(p,"setNull");await click(p,"setStar");
  await click(p,"sample");await click(p,"chinese");
  await set(p,"charge",-.99);await set(p,"rho",1);
  await geometry(p,"extreme-charge");
  await p.goto(url+"#zh");await p.waitForFunction(()=>document.documentElement.lang==="zh-Hans");
  await p.goto(url);await p.waitForFunction(()=>document.documentElement.lang==="en");
  await p.goto(url+"?view=charge&lang=zh");
  assert.equal(await p.locator("html").getAttribute("lang"),"zh-Hans");
  assert.ok(await p.locator("#qView").isVisible());
  checks.controls=true;
}

async function responsive(browser){
  const p=await open(browser,{isMobile:true,hasTouch:true,deviceScaleFactor:2,viewport:{width:390,height:844}});
  await p.goto(url+"?lang=zh");
  await shot(p,"mobile-kerr-zh");
  const box=await p.locator("#inputWheel").boundingBox();
  await p.touchscreen.tap(box.x+box.width/2,box.y+box.height*.2);
  assert.ok(Math.abs(102-Number(await p.locator("#psi").inputValue()))<=1);
  await p.locator("#viewCharge").tap();
  await shot(p,"mobile-charged-zh");
  await p.locator("#viewKerr").tap();await p.locator("#english").tap();
  await shot(p,"mobile-kerr-en");
  checks.touch=true;
  for(const width of [320,360,375,390,430,540,541,720,760,761,800,900,901,960,1024,1280,1440]){
    await p.setViewportSize({width,height:844});
    for(const language of ["english","chinese"]){
      await p.evaluate(lang=>{
        document.getElementById(lang).click();
        document.getElementById("viewKerr").click();
        document.getElementById("kDetails").open=true;
        if(!document.getElementById("terms").checked)document.getElementById("terms").click();
        document.getElementById("fast").click();
        document.getElementById("imagZero").click();
      },language);
      await geometry(p,width+"/"+language+"/Kerr");
      if(width===320||width===390||width===900){
        await set(p,"radius",5.67);
        await set(p,"psi",217);
        await geometry(p,width+"/"+language+"/finite-terms");
        if(width===390&&language==="chinese")await shot(p,"mobile-terms-zh");
      }
      await p.evaluate(()=>{
        document.getElementById("viewCharge").click();
        document.getElementById("qDetails").open=true;
      });
      await geometry(p,width+"/"+language+"/charged");
    }
  }
  await p.context().close();
}
async function linkTests(browser){
  const p=await open(browser);
  await p.goto(url);
  assert.ok(await p.locator("#share").isHidden());
  assert.ok(await p.locator("#saveOffline").isHidden());
  assert.equal(await p.locator('meta[name="author"]').getAttribute("content"),"Alan Zhang");
  const footLinks = await p.locator(".foot-links a").evaluateAll(links=>links.map(a=>a.getAttribute("href")));
  assert.deepEqual(footLinks,[
    "https://doi.org/10.5281/zenodo.25248655",
    "https://github.com/Ailun-Zhang/kerr-newman-love-numbers",
    "index.html"
  ]);
  const state=()=>p.evaluate(()=>{
    const q=!document.getElementById("qView").hidden;
    const labels=q?["sStar","chiStar","nullRatio","qVal","rhoVal","sVal","angleVal","qResponse","rank"]:
      ["chiVal","psiVal","rVal","wind","net","coeffValue","peakValue","kPhysical"];
    const check=q?["setStar","setNull","both"]:["weak","finite","realZero","imagZero"];
    return [document.documentElement.lang,q,
      ...labels.map(id=>document.getElementById(id).innerText),
      ...check.map(id=>document.getElementById(id).getAttribute("aria-pressed")),
      ...(q?[]:["terms","amplitude"].map(id=>document.getElementById(id).checked))];
  });
  const share=async()=>{
    await p.locator("#share").press("Enter");
    assert.ok(await p.locator("#linkBox").evaluate(x=>document.activeElement===x&&x.selectionStart===0&&x.selectionEnd===x.value.length));
    const href=await p.locator("#linkBox").inputValue();
    assert.ok(href.startsWith(virtual));
    const out=new URL(href);
    assert.ok(!out.searchParams.has("irrelevant")&&!out.hash);
    await p.keyboard.press("Escape");
    assert.ok(await p.locator("#shareLine").isHidden());
    assert.ok(await p.locator("#share").evaluate(e=>document.activeElement===e));
    return href;
  };
  const cases=[
    ["?chi=0.2&r=weak&psi=360","net","+120°"],
    ["?chi=0.9&r=weak&psi=360","net","−120°"],
    ["?lang=zh&chi=critical&r=weak&psi=0&terms=1","peakValue","响应为零 · 无峰"],
    ["?chi=0.9&r=real&psi=180&terms=1","peakValue","Zero response · no peak"],
    ["?chi=0.9&r=imag&psi=90","peakValue","Zero response · no peak"],
    ["?chi=0.9&r=5.57&psi=259&terms=1&relative=1","net","+360°"],
    ["?view=charge&q=0.2&rho2=0.5&s=critical&alpha=null","nullRatio","0.4008623"],
    ["?lang=zh&view=charge&q=-0.2&rho2=-0.5&s=critical&alpha=0","nullRatio","−0.4008623"],
    ["?view=charge&q=0.18&rho2=-1&s=0.751&alpha=null","rank","2 / 4"],
    ["?view=charge&q=-0.88&rho2=0.5&s=0.445&alpha=63","angleVal","63°"]
  ];
  for(const [suffix,id,expected]of cases){
    await p.goto(virtual+suffix+"&irrelevant=omit");
    assert.equal(await read(p,id),expected);
    const prior=await state(),href=await share();
    assert.equal(href,virtual+suffix);
    await p.goto(href);
    assert.deepEqual(await state(),prior);
    assert.equal(await share(),href);
    checks.urlRoundTrips=(checks.urlRoundTrips||0)+1;
  }
  await p.goto(virtual+"index.html?chi=0.7&r=1.163&psi=23");
  await click(p,"chinese");
  await click(p,"critical");
  await click(p,"firstAngle");
  const generated=await share();
  assert.equal(generated,virtual+"index.html?lang=zh&chi=critical&r=weak&psi=0");
  await p.goto(generated);
  assert.equal(await read(p,"net"),"两个零点");
  await click(p,"viewCharge");await click(p,"setStar");await click(p,"setNull");
  const before=await state(),unlocked=await share();
  await p.goto(unlocked);
  assert.deepEqual(await state(),before);
  assert.equal(await p.locator("#setStar").getAttribute("aria-pressed"),"false");
  assert.equal(await p.locator("#setNull").getAttribute("aria-pressed"),"false");
  checks.urlRoundTrips+=2;
  for(const bad of [
    "?chi=Infinity&r=NaN&psi=-201",
    "?chi=1&r=real&psi=700&terms=abc",
    "?chi=%3Cimg%20src=x%3E&r=123456&psi=hello",
    "?chi=0.3&chi=0.9&r=real&psi=1e800"
  ]){
    await p.goto(virtual+bad);
    assert.equal(await read(p,"chiVal"),"0.200");
    assert.equal(await read(p,"psiVal"),"40°");
    assert.equal(await read(p,"rVal"),"→ 0");
  }
  await p.goto(virtual+"?view=charge&q=3&rho2=-4&s=1&alpha=NaN");
  assert.equal(await read(p,"qVal"),"0.20");assert.equal(await read(p,"rhoVal"),"0.50");
  assert.equal(await read(p,"rank"),"1 / 3");
  checks.invalidInputs=5;
  await p.goto(virtual+"?lang=zh&chi=0.9&r=imag&psi=90&terms=1");
  // Chromium's native download manager bypasses Playwright routing for the
  // download attribute. Check that native link as written. Then replay its
  // target as an intercepted attachment to exercise the transfer offline.
  const offline=p.locator("#saveOffline");
  assert.equal(await offline.evaluate(a=>a.href),virtual+"index.html");
  assert.equal(await offline.getAttribute("download"),"kerr-newman-love-numbers.html");
  await p.route(virtual+"index.html",route=>route.fulfill({
    status:200,contentType:"text/html; charset=utf-8",body:html,
    headers:{"Content-Disposition":'attachment; filename="kerr-newman-love-numbers.html"'}
  }),{times:1});
  await offline.evaluate(a=>a.removeAttribute("download"));
  const next=p.waitForEvent("download");
  await click(p,"saveOffline");
  const download=await next,stream=await download.createReadStream();
  const parts=[];
  for await(const part of stream)parts.push(part);
  assert.ok(Buffer.concat(parts).equals(html));await download.delete();
  checks.attachmentReplayMatches=true;
  await offline.evaluate(a=>a.setAttribute("download","kerr-newman-love-numbers.html"));
  for(const width of [320,390,540,760,875,876,900,1099,1101,1366]){
    await p.setViewportSize({width,height:880});
    for(const language of ["english","chinese"]){
      await click(p,language);
      for(const view of ["viewKerr","viewCharge"]){
        await click(p,view);
        await click(p,"share");
        await geometry(p,"link/"+width+"/"+language+"/"+view);
        if(width===390&&language==="chinese"&&view==="viewKerr")await shot(p,"share-mobile-zh");
        if(width===1366&&language==="english"&&view==="viewCharge")await shot(p,"share-charge-en");
        await click(p,"closeLink");
      }
    }
  }
  await p.context().close();
}
async function main(){
  const browser=await chromium.launch({
    ...(channel==="chromium"?{}:{channel}),headless:true,
    args:["--disable-background-networking","--disable-component-update","--no-first-run"]
  });
  try{
    const p=await open(browser);
    console.log("Browser",channel,browser.version());
    await p.goto(url);await numerical(p);await interactions(p);
    await p.context().close();
    await responsive(browser);
    await linkTests(browser);
    assert.deepEqual(issues,[]);assert.deepEqual(requests,[]);
    console.log("Browser checks",JSON.stringify({...checks,errors:issues.length,externalRequests:requests.length}));
  }finally{await browser.close()}
}
main().catch(e=>{console.error(e.stack||e);if(issues.length)console.error(issues);process.exitCode=1});
