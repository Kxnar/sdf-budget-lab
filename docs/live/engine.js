// Finds the result for an object and a budget. It knows nothing about the page.
//
// Built-in objects come from field files. A visitor's mesh gets its own worker,
// which fits it once and then solves every budget, the wanted one first. The
// worker behind the mesh on screen stays alive until something else is shown, so
// a rejected or cancelled import can go back to it.
import { loadFields } from "./fields.js";
import { prepare } from "./tables.js";

export function createEngine({ budgets, onprogress, onresult, onerror }) {
    const files = new Map(); // Object to a promise of its results by budget.
    const sessions = new Map(); // Mesh to its worker and the results so far.
    let wanted = {};
    let shown = null;

    function deliver(model, results) {
        const result = results.get(wanted.budget);
        if (model !== wanted.model || !result) return;
        shown = model;
        stopOthers();
        prepareAll(results);
        onresult(result, model);
    }

    // Get the drawing tables ready for every budget. The slider reaches the nearest first.
    function prepareAll(results) {
        const away = ([budget]) => Math.abs(Math.log(budget / wanted.budget));
        const nearest = [...results].sort((a, b) => away(a) - away(b));
        prepare(nearest.map(([, { adaptive }]) => adaptive.data));
    }

    function stopOthers() {
        for (const [model, { worker }] of sessions) {
            if (model === wanted.model || model === shown) continue;
            worker.terminate();
            sessions.delete(model);
        }
    }

    function load(model) {
        if (!files.has(model)) files.set(model, loadFields(model.key));
        files.get(model).then(
            (results) => deliver(model, results),
            (error) => {
                files.delete(model); // Choosing it again tries again.
                if (model === wanted.model) onerror(error, model);
            },
        );
    }

    function fit(model) {
        const worker = new Worker("worker.js");
        const session = { worker, results: new Map() };
        sessions.set(model, session);
        const fail = (message) => {
            worker.terminate();
            sessions.delete(model);
            if (model === wanted.model) onerror(Error(message), model);
        };
        worker.onerror = (event) => fail(event.message || "The solver did not start.");
        worker.onmessage = ({ data }) => {
            if (data.type === "error") return fail(data.message);
            if (data.type === "progress") {
                if (model === wanted.model) onprogress(data.done, model);
                return;
            }
            session.results.set(data.budget, data);
            if (data.budget === wanted.budget) deliver(model, session.results);
            else if (model === shown) prepareAll(session.results);
        };
        worker.postMessage({ file: model.file, budgets, budget: wanted.budget });
    }

    return {
        request(model, budget) {
            wanted = { model, budget };
            stopOthers();
            if (!model.file) return load(model);
            const session = sessions.get(model);
            if (!session) return fit(model);
            if (session.results.has(budget)) deliver(model, session.results);
            else session.worker.postMessage({ budget });
        },
        stop() {
            wanted = {};
            shown = null;
            stopOthers();
        },
    };
}
