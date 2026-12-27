// Talks to the worker. It knows nothing about the page.
//
// The worker handles one request at a time. Only the newest waiting request is
// kept, so a fast drag skips budgets instead of queueing them.
export function createEngine({ onprogress, onresult, onreject, onfail }) {
    const worker = new Worker("worker.js");
    let waiting = null;
    let running = null;
    let latest = null;
    let fittedFile;

    function next() {
        if (running || !waiting) return;
        running = waiting;
        waiting = null;
        const { model, budget } = running;
        // A mesh is only sent once. The worker keeps it fitted.
        const file = model.file === fittedFile ? undefined : model.file;
        worker.postMessage({ id: model.id, budget, file });
    }

    worker.onerror = (event) => onfail(Error(event.message || "The worker did not start."));
    worker.onmessage = ({ data }) => {
        if (data.type === "progress") {
            if (running.model === latest.model) onprogress(data.done, running.model);
            return;
        }
        const { model } = running;
        running = null;
        const wanted = model === latest.model;
        if (data.type === "error") {
            // Only a visitor's mesh can be rejected. Anything else is a fault.
            if (!model.file || model.file === fittedFile) return onfail(Error(data.message));
            if (wanted) onreject(data.message);
        } else {
            fittedFile = model.file;
            if (wanted) onresult(data, model, !waiting);
        }
        next();
    };

    return {
        request(model, budget) {
            latest = waiting = { model, budget };
            next();
        },
        stop() {
            worker.terminate();
        },
    };
}
