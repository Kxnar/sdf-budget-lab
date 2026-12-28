// Look up the 8-bit grid that the solver is compared with. The page uses two functions:
//   uniformGrid(p)  the value at p, by trilinear interpolation
//   gridWalk(...)   the first point on a ray with a value below zero
// The C++ side is ByteGrid in src/apps/live_grid.hpp. To read the grid in another way,
// or to compare with something else, change that file, this one and grid.js.

// One trilinear cell: value = offset + scale * blend of the corner samples.
struct Cell {
    vec3 low;
    float width;
    float offset, scale;
    // No value in the cell is below this, so a positive one means no surface.
    float lowest;
    vec4 near, far;
};

// codec.glsl uses this too.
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

// The first point on the ray with a value below zero, or -1. Along a ray a trilinear
// cell is a cubic, so its first crossing can be found without stepping.
float gridWalk(vec3 origin, vec3 ray, vec3 inverse, float t, float end) {
    for (int i = 0; i < 512 && t < end; ++i) {
        // Look up the cell just beyond the boundary.
        vec3 uv, p = clamp(origin + ray * (t + 1e-5), -1., 1.);
        Cell c = gridCell(p, uv);
        vec3 leave = (c.low + c.width * step(0., ray) - origin) * inverse;
        float next = min(min(leave.x, min(leave.y, leave.z)), end);
        if (c.lowest < 0. && next > t) {
            vec3 from = (origin + ray * t - c.low) / c.width;
            vec3 along = ray * (next - t) / c.width;
            vec4 f;
            for (int k = 0; k < 4; ++k) {
                vec3 q = from + along * float(k) / 3.;
                f[k] = valueIn(c, q);
            }
            if (f.x < 0.) return t;
            // Cubic through values at 0, 1/3, 2/3 and 1.
            float a = 4.5 * (f.w - f.x + 3. * (f.y - f.z));
            float b = 9. * f.x - 22.5 * f.y + 18. * f.z - 4.5 * f.w;
            float d = -5.5 * f.x + 9. * f.y - 4.5 * f.z + f.w;
            // Split at the turning points. Each piece can cross zero only once.
            vec2 turn = vec2(1.);
            float root = b * b - 3. * a * d;
            if (root > 0.) {
                float q = -(b + (b < 0. ? -1. : 1.) * sqrt(root));
                vec2 s = vec2(abs(a) > 1e-9 ? q / (3. * a) : 1., abs(q) > 1e-9 ? d / q : 1.);
                s = clamp(s, 0., 1.);
                turn = vec2(min(s.x, s.y), max(s.x, s.y));
            }
            float low = 0.;
            for (int k = 0; k < 3; ++k) {
                float high = k == 0 ? turn.x : k == 1 ? turn.y : 1.;
                if (((a * high + b) * high + d) * high + f.x < 0.) {
                    for (int j = 0; j < 14; ++j) {
                        float mid = .5 * (low + high);
                        if (((a * mid + b) * mid + d) * mid + f.x < 0.) high = mid;
                        else low = mid;
                    }
                    return t + high * (next - t);
                }
                low = high;
            }
        }
        t = max(next, t + 1e-5);
    }
    return -1.;
}
