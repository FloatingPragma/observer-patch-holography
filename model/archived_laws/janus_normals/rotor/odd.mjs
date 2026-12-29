export function oddSign(p,v,ticket) {
  const j = ticket%15;
  const x = sideNormal(v,ticket);
  if (x && (sideNormal(p,ticket) || Math.abs(projections[v][j]) > .7)) return x;
  const [i,k] = pairs[j];
  const turn = sign(dot(v,i)*dot(p,k)-dot(v,k)*dot(p,i));
  if (!turn) throw Error("Missing orientation");
  const orientation = Math.floor(ticket/15)&1 ? 1 : -1;
  return orientation * turn * (Math.abs(projections[p][j]) > .7 ? -1 : 1);
}
