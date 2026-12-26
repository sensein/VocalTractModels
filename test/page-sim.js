/* The page with a simulated speaker in place of microphone and headphones, for
 * trying and checking it:  index.html?simulate   The speaker opposes 35% of a
 * shift after about 110 ms. Sound is computed in real time and not played. */
import { fakeAudio } from './fake-audio.js?v=c24ae3c';
import { Speaker } from './speaker.js?v=c24ae3c';
export function install(S) {
  const $ = id => document.getElementById(id), sp = new Speaker({ gain: .35, gainF0: .35, noise: 3e-4 }), text = id => $(id).textContent; let next = 0, was = '';
  const talk = () => { if (sp.n >= next) { sp.finish(); sp.utter(80, 900); next = sp.n + 60000; } };
  const { env } = fakeAudio(h => {
    sp.leak = /^(Playing sweeps|Searching)/.test(text('delayout')) && S.busy && !S.running && document.activeElement?.id !== 'leak' ? .3 : 0;
    if (S.running) { const p = S.io.wait ? text('prompt') : ''; if (p && !was) sp.utter(250, 2600); if (!p && was) sp.finish(); was = p; } else if (S.hearing || S.listening || (S.busy && /^Now speak/.test(text('calprompt') + text('checkprompt')))) talk(); else if (sp.speak && !S.running) sp.finish();
    return sp.room(h);
  }, { queue: [6, 3, 5, 1, 4, 2, 1], realtime: true });
  S.io.env = env; $('testing').replaceChildren(Object.assign(document.createElement('strong'), { textContent: 'Simulated speaker. ' }), 'No microphone is used and no sound is played.'); if (!$('who').value) $('who').value = 'sim';
}
