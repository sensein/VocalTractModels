/* Trials are kept in this browser (IndexedDB) as they are recorded, so that a
 * closed tab does not lose a session. Nothing leaves the device. */
const open = () => new Promise((ok, no) => { if (!globalThis.indexedDB) return no(new Error('no storage')); const q = indexedDB.open('browser-perturbation', 1); q.onupgradeneeded = () => { q.result.createObjectStore('sessions', { keyPath: 'id' }); q.result.createObjectStore('trials', { keyPath: ['session', 'n'] }); }; q.onsuccess = () => ok(q.result); q.onerror = () => no(q.error); });
const run = async (stores, mode, f) => { const db = await open(); try { return await new Promise((ok, no) => { const t = db.transaction(stores, mode), r = f(t); t.oncomplete = () => ok(r?.result ?? r); t.onerror = () => no(t.error); t.onabort = () => no(t.error); }); } finally { db.close(); } };
const range = id => IDBKeyRange.bound([id, 0], [id, 1e9]);
export const saveSession = s => run(['sessions'], 'readwrite', t => { t.objectStore('sessions').put(s); });
export const saveTrial = (session, n, trial) => run(['trials'], 'readwrite', t => { t.objectStore('trials').put({ session, n, trial }); });
export const listSessions = () => run(['sessions'], 'readonly', t => t.objectStore('sessions').getAll());
export const loadTrials = async id => (await run(['trials'], 'readonly', t => t.objectStore('trials').getAll(range(id)))).map(r => r.trial);
export const deleteSession = id => run(['sessions', 'trials'], 'readwrite', t => { t.objectStore('sessions').delete(id); t.objectStore('trials').delete(range(id)); });
