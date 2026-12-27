// Look up the solver's packed field. The rest of the page uses three functions:
//   adaptiveCell(p, uv)  the trilinear cell at p, for the ray walk
//   adaptive(p)          the value at p
//   cellCost(p, uv, width)  bytes stored for the region at p, for the cost view
//
// A leaf is a brick: a small grid of samples stored as residuals from a plane.
// The first five levels are indexed by a transient 32³ texture. Its entries
// point into the actual payload, including any deeper branches.
uniform highp usampler2D words;
uniform highp usampler3D indexMap;
// By kind: cells per side, bits per sample and record bytes. By step: its size.
uniform highp sampler2D layouts;
// Bytes stored for each cell of an 8³ grid, for the cost view.
uniform highp sampler3D costs;

uint word(uint address) {
    return texelFetch(words, ivec2(address & 255u, address >> 8u), 0).r;
}

// The 32 bits starting at any bit of the payload.
uint bitsAt(uint bit) {
    uint shift = bit & 31u, first = word(bit >> 5u);
    return shift == 0u ? first : (first >> shift) | (word((bit >> 5u) + 1u) << (32u - shift));
}

vec4 unpack8(uint v) {
    return vec4((uvec4(v) >> uvec4(0, 8, 16, 24)) & 255u);
}

struct Leaf {
    vec3 uv;      // Position in the leaf, 0 to 1.
    float width;  // The leaf's width.
    float cells;  // Cells per side. A plane alone has none.
    uint bits;
    uint samples; // Bit address of the first sample.
    float offset, step;
    vec3 slope;
};

Leaf leafAt(vec3 p) {
    // Multiply before adding so a negative coordinate near zero stays on
    // the correct side of a split plane.
    vec3 q = p * 16.0;
    ivec3 cell = clamp(ivec3(floor(q)) + 16, ivec3(0), ivec3(31));
    uint entry = texelFetch(indexMap, cell, 0).r;
    uint at = entry & 0xfffffu, kind = (entry >> 20u) & 255u, depth = entry >> 28u;
    vec3 rest = q - vec3(cell - 16);
    for (int i = 0; i < 8 && kind == 0u; ++i) {
        rest *= 2.0;
        ivec3 oct = min(ivec3(rest), ivec3(1));
        rest -= vec3(oct);
        int child = oct.x + 2 * oct.y + 4 * oct.z;
        uvec2 kinds = uvec2(bitsAt(8u * at), bitsAt(8u * at + 32u));
        at = bitsAt(8u * at + 64u);
        for (int c = 0; c <= child; ++c) {
            kind = (kinds[c >> 2] >> (8 * (c & 3))) & 255u;
            if (c < child) at += uint(texelFetch(layouts, ivec2(kind, 0), 0).z);
        }
        ++depth;
    }
    Leaf l;
    l.width = 2.0 / float(1u << depth);
    float halfN = 1.0 / l.width;
    vec3 v = p * halfN;
    l.uv = v - clamp(floor(v), vec3(-halfN), vec3(halfN - 1.0));
    vec4 layout_ = texelFetch(layouts, ivec2(kind, 0), 0);
    l.cells = layout_.x;
    l.bits = uint(layout_.y);
    uint head = bitsAt(8u * at), tail = bitsAt(8u * at + 32u);
    l.offset = float((int(head) << 16) >> 16) / 4096.;
    l.step = 0.;
    l.slope = vec3(0.);
    if (l.cells > 0.) l.step = texelFetch(layouts, ivec2((head >> 16u) & 255u, 0), 0).w;
    // Three signed bytes, after the step byte if there is one.
    uint packedSlope = l.cells > 0. ? (head >> 24u) | (tail << 8u) : (head >> 16u) | (tail << 16u);
    if (l.cells != 1.) {
        ivec3 s = (ivec3(packedSlope) << ivec3(24, 16, 8)) >> 24;
        l.slope = vec3(s) * l.width / 64.;
    }
    l.samples = 8u * (at + (l.cells == 0. ? 5u : l.cells == 1. ? 3u : 6u));
    return l;
}

float planeAt(Leaf l, vec3 u) {
    return l.offset + dot(l.slope, u - .5);
}

// The eight samples around a cell, in units of the step.
void cornersOf(Leaf l, vec3 cell, out vec4 near, out vec4 far) {
    near = far = vec4(0.);
    if (l.cells == 0.) return;
    uint n = uint(l.cells) + 1u, mask = (1u << l.bits) - 1u;
    uvec3 i = uvec3(cell);
    uint base = i.x + n * (i.y + n * i.z);
    uvec4 row = uvec4(base, base + n, base + n * n, base + n * n + n);
    vec2 pairs[4];
    for (int k = 0; k < 4; ++k) {
        uint two = bitsAt(l.samples + row[k] * l.bits);
        pairs[k] = vec2(two & mask, (two >> l.bits) & mask);
    }
    near = vec4(pairs[0], pairs[1]);
    far = vec4(pairs[2], pairs[3]);
}

Cell adaptiveCell(vec3 p, out vec3 uv) {
    Leaf l = leafAt(p);
    Cell c;
    c.offset = 0.;
    c.scale = 1.;
    c.width = l.width;
    float n = 1.0 / l.width;
    c.low = clamp(floor(p * n), vec3(-n), vec3(n - 1.0)) * l.width;
    uv = l.uv;
    // Residuals are never negative, so the plane is a lower bound for the whole
    // leaf. When it is positive the ray can cross the leaf in one go.
    c.lowest = l.offset - .5 * dot(abs(l.slope), vec3(1.));
    if (c.lowest > 0.) return c;
    float side = max(l.cells, 1.);
    vec3 cell = min(floor(l.uv * side), side - 1.);
    uv = l.uv * side - cell;
    c.width = l.width / side;
    c.low += cell * c.width;
    cornersOf(l, cell, c.near, c.far);
    vec4 x = vec4(0., 1., 0., 1.), y = vec4(0., 0., 1., 1.);
    float low = planeAt(l, cell / side);
    vec3 rise = l.slope / side;
    vec4 plane = low + rise.x * x + rise.y * y;
    c.near = plane + l.step * c.near;
    c.far = plane + rise.z + l.step * c.far;
    vec4 least = min(c.near, c.far);
    c.lowest = min(min(least.x, least.y), min(least.z, least.w));
    return c;
}

float adaptive(vec3 p) {
    Leaf l = leafAt(p);
    float side = max(l.cells, 1.);
    vec3 cell = min(floor(l.uv * side), side - 1.);
    vec4 near, far;
    cornersOf(l, cell, near, far);
    return planeAt(l, l.uv) + l.step * interpolate8(near, far, l.uv * side - cell);
}

// The region is one cell of the 8³ grid in codec.js. The outline is the leaf's.
float cellCost(vec3 p, out vec3 uv, out float width) {
    Leaf l = leafAt(p);
    uv = l.uv;
    width = l.width;
    ivec3 region = clamp(ivec3(floor(p * 4.)) + 4, ivec3(0), ivec3(7));
    return texelFetch(costs, region, 0).r;
}
