/* The page with a simulated speaker in place of microphone and headphones, for
 * trying and checking it:  index.html?simulate   The speaker opposes 35% of a
 * shift after about 110 ms. Sound is computed in real time and not played. */
import { fakeAudio } from './fake-audio.js?v=993bd76';
import { Speaker } from './speaker.js?v=993bd76';
export function install(S) {
  const $ = id => document.getElementById(id), sp = new Speaker({ gain: .35, gainF2: .35, gainF0: .35, noise: 3e-4 }), text = id => $(id).textContent; let next = 0, was = '', vow = false;
  const talk = () => { if (sp.n >= next) { sp.finish(); sp.utter(80, 900); next = sp.n + 60000; } };
  const { env } = fakeAudio(h => {
    sp.leak = /^(Playing sweeps|Searching)/.test(text('delayout')) && S.busy && !S.running && document.activeElement?.id !== 'leak' ? .3 : 0;
    const v = /^(ih|eh|ae)/.exec(text('vowprompt'))?.[1]; if (v && S.io.wait && !sp.speak) { [sp.f1, sp.f2] = { ih: [430, 2010], eh: [580, 1800], ae: [720, 1690] }[v]; sp.utter(250, 1400); } else if (!v && vow) { sp.finish(); sp.f1 = 580; sp.f2 = 1800; } vow = !!v; if (v) return sp.room(h);
    if (S.running) { const p = S.io.wait ? text('prompt') : ''; if (p && !was) sp.utter(250, 2600); if (!p && was) sp.finish(); was = p; } else if (S.hearing || S.listening || (S.busy && /^Now speak/m.test(text('calprompt') + '\n' + text('checkprompt')))) talk(); else if (sp.speak && !S.running) sp.finish();
    return sp.room(h);
  }, { queue: [6, 3, 5, 1, 4, 2, 1], realtime: true });
  S.io.env = env; $('testing').replaceChildren(Object.assign(document.createElement('strong'), { textContent: 'Simulated speaker. ' }), 'No microphone is used and no sound is played.'); if (!$('who').value) $('who').value = 'sim';
}
