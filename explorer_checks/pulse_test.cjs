/* Additional offline tests of the pulse projection. No network requests. */
const {chromium}=require('playwright'),assert=require('node:assert/strict'),path=require('node:path'),{pathToFileURL}=require('node:url');
const file=pathToFileURL(process.env.EXPLORER_PATH||path.join(__dirname,'..','docs','index.html')).href;
(async()=>{
 const browser=await chromium.launch({channel:process.argv[2]||"chrome",headless:true});
 try{
 const page=await browser.newPage({viewport:{width:1400,height:890},offline:true});
 const problems=[];
 page.on('pageerror',e=>problems.push(e.message));
 page.on('request',r=>{if(/^https?:/.test(r.url()))problems.push(r.url())});
 await page.goto(file+'?chi=critical&r=weak&psi=0#pulse');
 const result=await page.evaluate(()=>{
   const f=window.TidalFigure,star=f.star;
   let e=0,monotone=true,bound=0,prev=-1;
   for(let j=0;j<=999;j++){
    const x=j/1000,v=f.pulseQ(x),q=f.pulsePredict(x);
    e=Math.max(e,Math.abs(f.fromPulse(v)-x));
    monotone=monotone&&v>prev;prev=v;
    const den=179+707*q;bound=Math.max(bound,Math.abs((56-28*q)/den-x*x));
   }
   return {e,monotone,bound,zero:f.pulsePredict(star),peak:f.pulseQ(star),ends:[f.pulseThird(-1),f.pulseThird(1)]};
 });
 console.log(result);assert.ok(result.e<2e-14&&result.monotone&&result.bound<1e-13);
 assert.equal(result.zero,0);assert.deepEqual(result.ends,[0,0]);assert.ok(Math.abs(result.peak-6.21513073189024)<1e-13);
 const shot=async name=>{if(process.env.UI_OUT)await page.locator('#pulse').screenshot({path:path.join(process.env.UI_OUT,name+'.png')})};
 await shot('pulse0');
 for(const [i,sign]of [['pulseSmall',1],['pulseLarge',-1],['pulseZero',0]]){
   await page.locator('#'+i).click();
   const r=await page.locator('#pulseOut').innerText();
   assert.equal(Math.sign(Number(r.split(' = ')[1].replace('−','-'))),sign);
   if(sign==1)await shot('pulse1');
 }
 const slider=page.locator('#quadControl');
 await slider.evaluate(e=>{e.value='10.57';e.dispatchEvent(new Event('input',{bubbles:true}))});
 assert.equal(await page.locator('#quadOut').innerText(),'10.5700');
 await page.locator('#chinese').click();
 assert.ok((await page.locator('#pulseTitle').innerText()).includes('四极'));
 for(const size of [320,360,390,520,800,1024,1366]){
   await page.setViewportSize({width:size,height:840});
   await page.evaluate(()=>new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve))));
   assert.equal(await page.evaluate(()=>document.documentElement.scrollWidth>innerWidth+1),false);
   if(size==390)await shot('pulsemobile');
 }
 await page.locator('#viewCharge').click();assert.ok(await page.locator('#pulse').isHidden());
 await page.locator('#viewKerr').click();assert.ok(await page.locator('#pulse').isVisible());
 assert.deepEqual(problems,[]);
 console.log('PASS pulse inversion at 1000 spins, Eq. (41), null, polarity, languages, 7 viewport sizes, charged visibility and offline requests');
 }finally{await browser.close()}
})().catch(e=>{console.error(e);process.exitCode=1});