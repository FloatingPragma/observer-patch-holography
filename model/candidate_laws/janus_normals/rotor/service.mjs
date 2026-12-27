// Use only the two reports, the public direction chart and the private pole.
// This implementation updates the retained pair by adjacency in the chart.
import {SIDE, OPP} from "./janus-tables.js";
import {oddSign, answerNormal} from "./operation.mjs";
const axis = row => row[3] > 0 ? row[1] : OPP[row[1]];
const dot = (a,b) => a === b ? 1 : a === OPP[b] ? -1 : SIDE[a][b]/Math.sqrt(5);
const ports = Array.from({length:12}, (_,j) => j);
function orient(a,b,c) {
  const [u,v,w] = [a,b,c].map(x => [0,1,4].map(y => dot(x,y)));
  return u.reduce((sum,z,i) => sum+z*(v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3]),0);
}
const next = ports.map(p => ports.map(v => {
  if (p === v || p === OPP[v]) return v;
  const pair = ports.filter(x => dot(p,x) === dot(p,v) && dot(x,v) === 1/Math.sqrt(5)
                            && orient(v,p,x) > 1e-8);
  if (pair.length !== 1) throw Error("Need one leading direction");
  return pair[0];
}));

export function prepare(first, incoming) {
  const p = axis(first);
  if (!incoming) return {p, mode:"local"};
  const v = axis(incoming);
  const mode = incoming[2] < 0 ? (first[2] < 0 ? "once" : "forward")
                               : (first[2] < 0 ? "reverse" : "read");
  return {p, v, mode};
}

export function service(k, current, pole, reader, align=false) {
  const plain = v => answerNormal(v,pole,-1,1,0);
  if (!k) return plain(current);
  const {p:saved, v, mode} = reader;
  const p = align && mode !== "local" && dot(saved,v) < 0 ? OPP[saved] : saved;
  if (k === 1 && mode !== "read") {
    if (mode === "forward" || mode === "reverse") reader.edge = [v,next[p][v]];
    return plain(saved);
  }
  if (k === 2 && reader.edge) return plain(reader.edge[Number(mode === "forward")]);
  return compare(p, k === 2 && mode === "once" ? v : current, pole);
}

function compare(p,v,pole) {
  if (v === p || v === OPP[p]) return answerNormal(v,pole,-1,1,0);
  return oddSign(p,v,pole);
}
