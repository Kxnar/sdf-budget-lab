// The first five levels are indexed by a transient 32³ texture. Its entries
// point into the actual PackedField payload, including any depth-six branches.
uniform highp usampler2D words;
uniform highp usampler3D indexMap;
uniform highp sampler3D grid;
uniform int resolution;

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
        ivec3 oct = ivec3(greaterThanEqual(q - vec3(cell - 16), vec3(.5)));
        address = word(address + uint(oct.x + 2*oct.y + 4*oct.z)) >> 2u;
    }
    width = 2.0 / float(1u << depth);
    float halfN = 1.0 / width;
    vec3 v = p * halfN;
    uv = v - clamp(floor(v), vec3(-halfN), vec3(halfN - 1.0));
    return address;
}

float adaptive(vec3 p) {
    vec3 t;
    float width, bytes;
    uint a = locate(p, t, width, bytes);
    float offset = uintBitsToFloat(word(a));
    float scale = uintBitsToFloat(word(a+1u));
    return offset + scale * interpolate8(unpack8(word(a+2u)), unpack8(word(a+3u)), t);
}

float sampleGrid(ivec3 p) {
    return texelFetch(grid, p, 0).r;
}

float uniformGrid(vec3 p) {
    vec3 q = (p * .5 + .5) * float(resolution - 1);
    ivec3 i = clamp(ivec3(floor(q)), ivec3(0), ivec3(resolution - 2));
    vec4 lo = vec4(sampleGrid(i), sampleGrid(i+ivec3(1,0,0)),
                   sampleGrid(i+ivec3(0,1,0)), sampleGrid(i+ivec3(1,1,0)));
    vec3 t = q - vec3(i);
    i.z++;
    vec4 hi = vec4(sampleGrid(i), sampleGrid(i+ivec3(1,0,0)),
                   sampleGrid(i+ivec3(0,1,0)), sampleGrid(i+ivec3(1,1,0)));
    return interpolate8(lo, hi, t);
}
