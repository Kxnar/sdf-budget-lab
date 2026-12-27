// Runs the survey of codec.js for tables.js.
import { survey } from "./codec.js";

onmessage = ({ data }) => {
    const tables = survey(new Uint8Array(data));
    postMessage(
        tables,
        Object.values(tables).map(({ buffer }) => buffer),
    );
};
