// Arithmetic and normal draws only. The caller runs the law,
// including ordering, consent, measurements, delivery and commitments.
import { readSync, writeSync } from 'node:fs';
import { pathToFileURL } from 'node:url';
import { join } from 'node:path';

const kernel = name => import(pathToFileURL(join(process.argv[2], name + '.js')));
const { Mesh } = await kernel('connection');
const { Loom } = await kernel('loom');
const { appointments } = await kernel('candidate');
const { PCG64, Generator } = await kernel('random');
const pcg = new PCG64(0);
const draws = new Generator(pcg);

// One request at a time. Never interpret a partial pipe read as a value.
function read(bytes, eof = false) {
  const block = Buffer.alloc(bytes);
  for (let pos = 0; pos < bytes;) {
    const n = readSync(0, block, pos, bytes - pos);
    if (!n) {
      if (!pos && eof) return null;
      throw new Error('incomplete arithmetic request');
    }
    pos += n;
  }
  return block;
}

function send(array) {
  const block = Buffer.from(array.buffer, array.byteOffset, array.byteLength);
  for (let pos = 0; pos < block.length;) {
    const n = writeSync(1, block, pos, block.length - pos);
    if (!n) throw new Error('short arithmetic reply');
    pos += n;
  }
}

const vector = n => new Float64Array(read(n * 8).buffer);
let mesh;
for (;;) {
  const header = read(5, true);
  if (!header) break;
  const n = header.readUInt32LE(1);
  switch (header.toString('ascii', 0, 1)) {
    case 'N': {
      // NumPy supplies the PCG state right before the first normal draw.
      // This sampler uses whole words. It never uses the buffered uint32.
      const state = read(32);
      const word = i => state.readBigUInt64LE(i) | (state.readBigUInt64LE(i + 8) << 64n);
      pcg.setState(word(0), word(16));
      send(draws.normal(n));
      const { state: { state: end } } = pcg.state;
      state.writeBigUInt64LE(BigInt.asUintN(64, end), 0);
      state.writeBigUInt64LE(end >> 64n, 8);
      send(state.subarray(0, 16));
      break;
    }
    case 'M': {
      const chart = JSON.parse(read(n).toString('utf8'));
      mesh = new Mesh(chart, appointments(chart));
      break;
    }
    case 'T':
      send(Loom.prototype.turns.call({ port: read(n) }, vector(n), new Float64Array(n)));
      break;
    case 'E': {
      if (mesh.seams !== n) throw new Error('seam count');
      const loops = new Float64Array(50 * mesh.size);
      const gradient = new Float64Array(50 * n);
      mesh.evaluate(vector(50 * n), loops, gradient);
      send(loops);
      send(gradient);
      break;
    }
    case 'S': {
      if (mesh.seams !== n) throw new Error('seam count');
      const next = new Float64Array(50 * n);
      const electric = new Float64Array(50 * n);
      mesh.step(vector(50 * n), vector(50 * n), vector(n), vector(50 * n), next, electric);
      send(next);
      send(electric);
      break;
    }
    default:
      throw new Error('unexpected arithmetic request');
  }
}
