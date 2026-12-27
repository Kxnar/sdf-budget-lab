// Shared by both methods, then the plain grid. The solver's lookup is codec.glsl.
// tests/live.cjs reads both decoders back and compares them with the C++ ones.
// One trilinear cell: value = offset + scale * blend of the corner samples.
struct Cell {
    vec3 low;
    float width;
    float offset, scale;
    // No value in the cell is below this, so a positive one means no surface.
    float lowest;
    vec4 near, far;
};

float interpolate8(vec4 a, vec4 b, vec3 t) {
    vec4 z = mix(a, b, t.z);
    vec2 y = mix(z.xy, z.zw, t.y);
    return mix(y.x, y.y, t.x);
}

float valueIn(Cell c, vec3 uv) {
    return c.offset + c.scale * interpolate8(c.near, c.far, uv);
}

// Red holds the 8-bit samples. Green holds the lowest sample of each grid cell,
// worked out on upload so that the ray walk can skip cells without a crossing.
uniform highp usampler3D grid;
uniform vec2 gridRange;
uniform int resolution;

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
