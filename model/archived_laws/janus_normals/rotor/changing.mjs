// Two new bin draws from the same Janus Normals menu. No rotation angle in the kernel.
import { readFileSync } from "node:fs";
import { OPP } from "./janus-tables.js";
import { menu, pairs, projections, drawNormal, answerNormal } from "./operation.mjs";
import { dot, ports, orient, next, service } from "./service.mjs";

const programs = JSON.parse(readFileSync(new URL("./programs.json",import.meta.url)));
const chart = ports.map(p => ports.map(b => {
  if (b === p || b === OPP[p]) return null;
  const target = dot(p,b) > 0 ? 1 : 2;
  const handed = (p,b,x) => Math.round(orient(p,b,x)*10);
  const image = ports.map(x => {
    const matches = ports.filter(y => dot(p,x) === dot(0,y) && dot(b,x) === dot(target,y)
                                && handed(p,b,x) === handed(0,target,y));
    if (matches.length !== 1) throw Error("Bad chart");
    return matches[0];
  });
  const lines = pairs.map((_,j) => {
    const result = [];
    for (const sign of [-1,1]) {
      pairs.forEach((_,k) => {
        if (ports.every(x => Math.abs(projections[x][j]-sign*projections[image[x]][k]) < 1e-8))
          result.push([k,sign]);
      });
    }
    if (result.length !== 1) throw Error("Bad normal image");
    return result[0];
  });
  return {image, lines};
}));

export function changing(k, current, pole, reader, rng, seed, index) {
  if (!k || reader.mode === "local") return service(k, current, pole, reader);
  const {p,v} = reader;
  const plain = x => answerNormal(x,pole,-1,1,0);
  if (k === 1) return plain(p);
  const b = current;
  if (b === p || b === OPP[p]) return plain(b === p ? next[p][v] : v);
  const {image,lines} = chart[p][b];
  const [col,flip] = lines[pole%15];
  const input = Math.min(image[v],OPP[image[v]]);
  const [,,rows] = programs.find(([ref,axis]) => ref === image[b] && axis === input);
  rng.seed(`order/${seed}/${index}`);
  const first = drawNormal(rng,0), second = drawNormal(rng,0);
  const bin = t => Number(menu[0][1].includes(t%15));
  const row = bin(first)+bin(second);
  const width = row === 1 ? 10 : 5;
  const ticket = menu[0][bin(first)].indexOf(first%15)+5*(Math.floor(first/15)%(2*width/5));
  const value = flip*(image[v] === input ? 1 : -1)*rows[row][col];
  return (ticket < width+value ? 1 : -1)*(Math.floor(pole/15)&1 ? 1 : -1);
}
