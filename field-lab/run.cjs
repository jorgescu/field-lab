const fs=require('node:fs'),F=require('./yee.js')
const limits=require('../studies/criteria.json')
const runs=JSON.parse(fs.readFileSync(0,'utf8'))
if(!Array.isArray(runs)||runs.length>10)throw Error('Batch limit')
// This runner compares archived presets against lossless reference values.
console.log(JSON.stringify(runs.map(input=>{
  const p={sigma:0,...input}
  if(p.sigma!==0)throw Error('Replay requires sigma = 0. Use the conductive panel for lossy media.')
  return {...F.run(p,limits),...(p.kind==='cavity'?{sweep:F.sweep(p,limits)}:{})}
})))
