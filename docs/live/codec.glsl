// Look up the solver's packed field. The rest of the page uses three functions:
//   adaptiveCell(p, uv)  the cell at p, for the ray walk
//   adaptive(p)          the value at p
//   cellCost(p, uv, width)  bytes stored for the region at p, for the cost view
// The ray walk assumes each cell is trilinear.
//
// The first five levels are indexed by a transient 32³ texture. Its entries
// point into the actual PackedField payload, including any deeper branches.
uniform highp usampler2D words;
uniform highp usampler3D indexMap;

uint word(uint address) {
    return texelFetch(words, ivec2(address & 255u, address >> 8u), 0).r;
}

vec4 unpack8(uint v) {
    return vec4((uvec4(v) >> uvec4(0, 8, 16, 24)) & 255u);
}

uint locate(vec3 p, out vec3 uv, out float width, out float bytes) {
    // Multiply before adding so a negative coordinate near zero stays on
    // the correct side of a split plane.
    vec3 q = p * 16.0;
    ivec3 cell = clamp(ivec3(floor(q)) + 16, ivec3(0), ivec3(31));
    uint entry = texelFetch(indexMap, cell, 0).r;
    uint depth = (entry >> 16u) & 7u;
    bytes = 20.0 + 144.0 * float(entry >> 19u);
    uint address = entry & 65535u;
    if (depth == 6u) {
        // A branch at depth five. Follow its descriptors, at most to depth eight.
        vec3 rest = q - vec3(cell - 16);
        for (; depth < 9u; ++depth) {
            rest *= 2.0;
            ivec3 oct = min(ivec3(rest), ivec3(1));
            rest -= vec3(oct);
            uint next = word(address + uint(oct.x + 2 * oct.y + 4 * oct.z));
            address = next >> 2u;
            if ((next & 3u) != 0u) break;
        }
    }
    width = 2.0 / float(1u << depth);
    float halfN = 1.0 / width;
    vec3 v = p * halfN;
    uv = v - clamp(floor(v), vec3(-halfN), vec3(halfN - 1.0));
    return address;
}

Cell adaptiveCell(vec3 p, out vec3 uv) {
    Cell c;
    float bytes;
    uint a = locate(p, uv, c.width, bytes);
    float n = 1.0 / c.width;
    c.low = clamp(floor(p * n), vec3(-n), vec3(n - 1.0)) * c.width;
    c.offset = uintBitsToFloat(word(a));
    c.scale = uintBitsToFloat(word(a + 1u));
    c.near = unpack8(word(a + 2u));
    c.far = unpack8(word(a + 3u));
    c.lowest = c.offset; // Sample 0 is the minimum of the eight corners.
    return c;
}

float adaptive(vec3 p) {
    vec3 uv;
    Cell c = adaptiveCell(p, uv);
    return valueIn(c, uv);
}


float cellCost(vec3 p, out vec3 uv, out float width) {
    float bytes;
    locate(p, uv, width, bytes);
    return bytes;
}
