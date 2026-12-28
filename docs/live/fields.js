// Finished fields for the built-in objects, written by src/apps/live_fields.cpp.
// A file is a header length, a JSON list with one record per budget, and then
// each budget's two payloads in the same order. Nothing here looks inside a payload.
export function parseFields(buffer) {
    const start = 4 + new DataView(buffer).getUint32(0, true);
    const records = JSON.parse(new TextDecoder().decode(new Uint8Array(buffer, 4, start - 4)));
    let at = start;
    for (const record of records) {
        for (const method of [record.adaptive, record.grid]) {
            method.data = buffer.slice(at, at + method.bytes);
            at += method.bytes;
        }
    }
    if (at !== buffer.byteLength) throw Error("The field file is incomplete.");
    return new Map(records.map((record) => [record.budget, record]));
}

export async function loadFields(name) {
    const response = await fetch(`fields/${name}.bin`);
    if (!response.ok) throw Error(`The field file is missing (${response.status}).`);
    return parseFields(await response.arrayBuffer());
}
