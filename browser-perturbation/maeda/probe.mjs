/* Speed and formants of Maeda's simulation as WebAssembly.
 * zig c++ -target wasm32-wasi -O3 -fno-exceptions -I../../vtsynth wrapper.cpp ../../vtsynth/vt_time.cpp -o maeda.wasm -mexec-model=reactor -Wl,--export=area,--export=setup,--export=run,--export=control,--export=malloc
 * node probe.mjs maeda.wasm */
import fs from 'node:fs'; import { FormantTracker } from '../dsp/formants.js';
const m = new WebAssembly.Module(fs.readFileSync(process.argv[2])), need = WebAssembly.Module.imports(m); const imp = {}; for (const i of need) (imp[i.module] ??= {})[i.name] = () => 0;
const x = new WebAssembly.Instance(m, imp).exports; x._initialize?.(); console.log('size', fs.statSync(process.argv[2]).size, 'bytes, imports', need.length);
const N = 128, p = x.malloc(4 * N), A = { neutral: Array(17).fill(3), a: [2.3, 1.2, 3.4, 1.64, 1.8, 2.2, 2.3, 2.4, 2.1, 3.6, 5.7, 7.3, 7.7, 8.1, 8.1, 5.7, 5] };       // the second is from vtsynth/tstsynth.m
for (const [rate, factor] of [[10000, 3], [16000, 2], [16000, 3], [48000, 1]]) for (const [k, a] of Object.entries(A)) {
  new Float32Array(x.memory.buffer, x.area(), 34).set(a.flatMap(v => [v, 1])); x.control(100, .2, 0, 8); x.setup(rate, factor, 17); const out = new Float32Array(rate * 2); const t = performance.now(); for (let i = 0; i + N <= out.length; i += N) { x.run(p, N); out.set(new Float32Array(x.memory.buffer, p, N), i); } const ms = performance.now() - t;
  let pk = 0; for (const v of out) pk = Math.max(pk, Math.abs(v)); let f = '';
  if (rate <= 16000) { const tr = new FormantTracker({ fs: rate, order: rate === 10000 ? 12 : 17, winMs: 30, prior: [600, 1400] }), pre = new Float64Array(8192); for (let i = 1; i < 8192; i++) pre[i] = out[rate + i] - .98 * out[rate + i - 1]; for (let e = 2000; e < 6000; e += 40) tr.process(pre, 8191, e, 1); f = `F1 ${tr.f[0].toFixed(0)} F2 ${tr.f[1].toFixed(0)} Hz`; }
  console.log(`${rate} Hz output, ${rate * factor} Hz simulation, ${k}: ${(ms / 20).toFixed(2)}% of real time, peak ${pk.toExponential(1)}, ${f}`);
}
