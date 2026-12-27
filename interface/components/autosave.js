// Unsaved work, kept in this browser (IndexedDB) and nowhere else. Python packs and
// unpacks it; to this file it is only text. Each command is answered once.

const DAYS_KEPT = 14;
const last = new WeakMap();

function open() {
  return new Promise((resolve, reject) => {
    const request = indexedDB.open("flare", 1);
    request.onupgradeneeded = () => {
      request.result.createObjectStore("saves", { keyPath: "session" });
      request.result.createObjectStore("traces");
    };
    request.onsuccess = () => resolve(request.result);
    request.onerror = () => reject(request.error);
  });
}

const answer = (request) =>
  new Promise((resolve, reject) => {
    request.onsuccess = () => resolve(request.result);
    request.onerror = () => reject(request.error);
  });

const finished = (transaction) =>
  new Promise((resolve, reject) => {
    transaction.oncomplete = () => resolve();
    transaction.onerror = () => reject(transaction.error);
    transaction.onabort = () => reject(transaction.error);
  });

const inSession = (session) => IDBKeyRange.bound([session], [session, []]);

function forget(transaction, session) {
  transaction.objectStore("saves").delete(session);
  transaction.objectStore("traces").delete(inSession(session));
}

const commands = {
  // Traces come first, in parts. The state that points to them comes last, so what is
  // stored can be opened at any moment.
  async save(db, { session, traces, state, info, keep }) {
    const transaction = db.transaction(["saves", "traces"], "readwrite");
    const stored = transaction.objectStore("traces");
    for (const [name, text] of Object.entries(traces)) {
      stored.put(text, [session, name]);
    }
    if (state) {
      const time = Date.now();
      transaction.objectStore("saves").put({ ...info, session, state, time });
      const wanted = new Set(keep);
      stored.getAllKeys(inSession(session)).onsuccess = (event) => {
        for (const key of event.target.result) {
          if (!wanted.has(key[1])) stored.delete(key);
        }
      };
    }
    await finished(transaction);
  },

  async list(db) {
    const transaction = db.transaction(["saves", "traces"], "readwrite");
    const saves = await answer(transaction.objectStore("saves").getAll());
    const oldest = Date.now() - DAYS_KEPT * 86400000;
    for (const save of saves) {
      if (save.time < oldest) forget(transaction, save.session);
    }
    await finished(transaction);
    return saves
      .filter((save) => save.time >= oldest)
      .sort((a, b) => b.time - a.time)
      .map(({ state, time, ...info }) => ({
        ...info,
        time: new Date(time).toLocaleString([], {
          dateStyle: "medium",
          timeStyle: "short",
        }),
      }));
  },

  async state(db, { session }) {
    const store = db.transaction("saves").objectStore("saves");
    return (await answer(store.get(session)))?.state ?? "";
  },

  async traces(db, { session, names }) {
    const store = db.transaction("traces").objectStore("traces");
    const found = names.map((name) => answer(store.get([session, name])));
    const texts = await Promise.all(found);
    return Object.fromEntries(names.map((name, i) => [name, texts[i] ?? ""]));
  },

  async remove(db, { session }) {
    const transaction = db.transaction(["saves", "traces"], "readwrite");
    forget(transaction, session);
    await finished(transaction);
  },
};

async function run(command) {
  let db;
  try {
    db = await open();
    const result = await commands[command.do](db, command);
    return { id: command.id, result: result ?? null };
  } catch (error) {
    // Private windows and full disks can refuse storage.
    return { id: command.id, error: String(error?.message || error) };
  } finally {
    db?.close();
  }
}

export default function ({ data, parentElement, setTriggerValue }) {
  if (!data?.id || last.get(parentElement) === data.id) return;
  last.set(parentElement, data.id);
  run(data).then((reply) => setTriggerValue("reply", reply));
}
