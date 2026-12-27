// Decoders for the two payloads. tests/live.cjs reads both back and compares
// them with the C++ decoders.
//
// The first five levels are indexed by a transient 32³ texture. Its entries
// point into the actual PackedField payload, including any deeper branches.
uniform highp usampler2D words;
uniform highp usampler3D indexMap;
// Red holds the 8-bit samples. Green holds the lowest sample of each grid cell,
// worked out on upload so that the ray walk can skip cells without a crossing.
uniform highp usampler3D grid;
uniform vec2 gridRange;
uniform int resolution;

struct Cell {
    vec3 low;
    float width;
    // Values run from offset to offset + 255 scale. No value in a cell is below
    // its lowest corner, so a cell with a positive one contains no surface.
    float offset, scale, lowest;
    vec4 near, far;
};

uint word(uint address) {
    return texelFetch(words, ivec2(address & 255u, address >> 8u), 0).r;
}

float interpolate8(vec4 a, vec4 b, vec3 t) {
    vec4 z = mix(a, b, t.z);
    vec2 y = mix(z.xy, z.zw, t.y);
    return mix(y.x, y.y, t.x);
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
    c.lowest = c.offset;
    return c;
}

float adaptive(vec3 p) {
    vec3 uv;
    Cell c = adaptiveCell(p, uv);
    return c.offset + c.scale * interpolate8(c.near, c.far, uv);
}

float sampleGrid(ivec3 p) {
    return float(texelFetch(grid, p, 0).r);
}

ivec3 gridIndex(vec3 p, out vec3 uv) {
    vec3 q = (p * .5 + .5) * float(resolution - 1);
    ivec3 i = clamp(ivec3(floor(q)), ivec3(0), ivec3(resolution - 2));
    uv = q - vec3(i);
    return i;
}

vec4 gridFace(ivec3 i) {
    return vec4(sampleGrid(i), sampleGrid(i + ivec3(1,0,0)),
                sampleGrid(i + ivec3(0,1,0)), sampleGrid(i + ivec3(1,1,0)));
}

Cell gridCell(vec3 p, out vec3 uv) {
    Cell c;
    ivec3 i = gridIndex(p, uv);
    c.width = 2.0 / float(resolution - 1);
    c.low = vec3(i) * c.width - 1.0;
    c.offset = gridRange.x;
    c.scale = gridRange.y;
    c.lowest = c.offset + c.scale * float(texelFetch(grid, i, 0).g);
    if (c.lowest < 0.0) {
        c.near = gridFace(i);
        c.far = gridFace(i + ivec3(0,0,1));
    }
    return c;
}

float uniformGrid(vec3 p) {
    vec3 uv;
    ivec3 i = gridIndex(p, uv);
    return gridRange.x + gridRange.y * interpolate8(gridFace(i), gridFace(i + ivec3(0,0,1)), uv);
}
