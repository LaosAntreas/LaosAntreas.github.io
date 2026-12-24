// Assembles index.html: inlines the solver/worker and the bundled Pretext into src/template.html.
//
//   npm i @chenglou/pretext@1.0.0 esbuild
//   echo "export * from '@chenglou/pretext'" > entry.js
//   npx esbuild entry.js --bundle --format=iife --global-name=Pretext --minify --outfile=src/pretext.iife.js
//   node build.mjs
import { readFileSync, writeFileSync } from 'node:fs';

const template = readFileSync('src/template.html', 'utf8');
const worker = readFileSync('src/sim-worker.js', 'utf8');
const pretext = readFileSync('src/pretext.iife.js', 'utf8');

for (const [name, src] of [['sim-worker.js', worker], ['pretext.iife.js', pretext]]) {
  if (/<\/script/i.test(src)) throw new Error(`${name} contains </script and cannot be inlined`);
}

// function replacers, so "$" sequences in the sources are kept literally
const html = template.replace('/*WORKER*/', () => worker).replace('/*PRETEXT*/', () => pretext);
writeFileSync('index.html', html);
console.log(`index.html  ${(html.length / 1024).toFixed(0)} KB`);
