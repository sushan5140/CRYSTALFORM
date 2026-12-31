// Exercise the actual embedded script with a minimal DOM. No browser required.
const fs=require('node:fs'), vm=require('node:vm'), assert=require('node:assert/strict');
const html=fs.readFileSync('index.html','utf8');
const el={};
for(const tag of html.match(/<[^>]+ id="[^"]+"[^>]*>/g)) {
 const id=tag.match(/ id="([^"]+)"/)[1];
 assert(!el[id]);
 el[id]={value:tag.match(/value="([^"]+)"/)?.[1]||'',innerHTML:'',clientWidth:640,
 setAttribute(k,v){this[k]=v}};
}
el.options.children=Array.from({length:5},()=>({setAttribute(k,v){this[k]=v}}));
let saved,clicked;
const document={getElementById:id=>el[id],body:{appendChild(){}},
 createElement:()=>({click(){clicked=this.download},remove(){}})};
const ctx=vm.createContext({document, window:{addEventListener(){}},Blob,
 URL:{createObjectURL:b=>{saved=b;return 'memory'},revokeObjectURL(){}},setTimeout(){}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
const cases=['At most 13 bins','14 bins','15 bins','16 bins','At least 17 bins'];
for(let i=0;i<cases.length;i++){
 el.options.children[i].onclick();
 assert.equal(el.countResult.textContent,cases[i])
}
async function run(){
 const records=[];
 for(let p=1;p<=50;p++){
  for(let s=150;s<=210;s++){
   const r=ctx.calculate(p,s);
   assert.equal(r.eq,s===200);assert.equal(Boolean(r.witness),s===200);
   assert.equal(r.rows.reduce((v,x)=>v+x[1],0),200);
   assert.equal(r.rows.reduce((v,x)=>v+x[2],0),200);
  }
  el.share.value=p;el.shift.value=200;el.share.oninput();el.export.onclick();
  assert.equal(clicked,'crystalform-witness.json');
  records.push(JSON.parse(await saved.text()));
 }
 for(const width of [340,640]){
  el.graph.clientWidth=width;
  for(const mode of ['blur','sticks'])for(const shift of [150,200,210]){
   el.shift.value=shift;el[mode].onclick();
   assert.equal(el.export.disabled,shift!==200);
   assert(!/NaN|Infinity|undefined/.test(el.graph.innerHTML));
   if(process.argv[2]){
    const svg='<svg xmlns="http://www.w3.org/2000/svg" viewBox="'+el.graph.viewBox+'"><rect width="100%" height="100%" fill="#101e32"/>'+el.graph.innerHTML+'</svg>';
    fs.writeFileSync(process.argv[2]+'/'+mode+width+'-'+shift+'.svg',svg)
   }
  }
 }
 el.reset.onclick();assert.equal(el.verdict.textContent,'Exact match');
 assert.equal(el.widthControl.hidden,false);
 console.log(JSON.stringify(records));
}
run().catch(e=>{console.error(e);process.exitCode=1});
