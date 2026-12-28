// Look up the solver's packed field. The rest of the page uses three functions:
//   adaptive(p)          the value at p
//   adaptiveWalk(...)    the first point on a ray with a value below zero
//   cellCost(p, uv, width)  bytes stored for the region at p, for the cost view
//
// A leaf is a brick: a small grid of samples stored as residuals from a plane.
// Near its faces it is blended with its neighbours. Its weight is one inside, a half
// on the face and zero a quarter of its own cell beyond it. The value is the weighted
// mean of the leaves in reach, as in BrickField::query_blended.
//
// codec.js lists the leaves in reach of each cell of a 32³ grid, and splits the cells
// near the surface in eight. The lists point into the payload, and every value is read
// from there.
uniform highp usampler2D words;
// First list entry, then the number of entries and the size of the clear block. For a
// split cell, the number of its first part and a zero size.
uniform highp usampler2D runs;
uniform highp usampler2D lists;
// Record address, kind and depth, then the leaf's place on the grid of its depth.
uniform highp usampler2D leaves;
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

struct Leaf {
    vec3 low;
    float width; // Of one cell. A plane alone counts as one cell.
    float cells; // Cells per side.
    uint at, kind;
};

// The leaves in reach of p. The run also holds throughout the box, unless the box is
// clear: then every leaf in it is positive.
struct Run {
    uint first, count;
    bool clear;
    vec3 low;
    float width;
};

Run runAt(vec3 p) {
    ivec3 cell = clamp(ivec3(floor(p * 16.)) + 16, ivec3(0), ivec3(31));
    int at = cell.x + 32 * (cell.y + 32 * cell.z);
    uvec2 entry = texelFetch(runs, ivec2(at & 255, at >> 8), 0).rg;
    float size = float(entry.y >> 16u), unit = 16.;
    Run run;
    run.clear = size > 0.;
    if (!run.clear) {
        cell = clamp(ivec3(floor(p * 32.)) + 32, ivec3(0), ivec3(63));
        ivec3 odd = cell & 1;
        at = int(entry.x) + odd.x + 2 * odd.y + 4 * odd.z;
        entry = texelFetch(runs, ivec2(at & 255, at >> 8), 0).rg;
        run.clear = (entry.y >> 16u) == 1u;
        size = 1.;
        unit = 32.;
    }
    run.first = entry.x;
    run.count = entry.y & 65535u;
    run.low = (vec3(cell) + 1. - size) / unit - 1.;
    run.width = (2. * size - 1.) / unit;
    return run;
}

Leaf listed(uint i) {
    uint leaf = texelFetch(lists, ivec2(i & 2047u, i >> 11u), 0).r;
    uvec2 entry = texelFetch(leaves, ivec2(leaf & 255u, leaf >> 8u), 0).rg;
    Leaf l;
    l.at = entry.x & 0xfffffu;
    l.kind = (entry.x >> 20u) & 255u;
    float width = 2. / float(1u << (entry.x >> 28u));
    l.low = vec3((uvec3(entry.y) >> uvec3(0, 10, 20)) & 1023u) * width - 1.;
    l.cells = max(texelFetch(layouts, ivec2(l.kind, 0), 0).x, 1.);
    l.width = width / l.cells;
    return l;
}

// One weight per axis, for x counted in the leaf's own cells.
vec3 weightsAt(Leaf l, vec3 x) {
    return clamp(.5 + 2. * min(x, l.cells - x), 0., 1.);
}

vec3 cellAt(Leaf l, vec3 x) {
    return clamp(floor(x), vec3(0.), vec3(l.cells - 1.));
}

// Values at the corners of a cell, with x fastest.
void cornersOf(Leaf l, vec3 cell, out vec4 near, out vec4 far) {
    vec4 layout_ = texelFetch(layouts, ivec2(l.kind, 0), 0);
    uint head = bitsAt(8u * l.at), tail = bitsAt(8u * l.at + 32u);
    float offset = float((int(head) << 16) >> 16) / 4096.;
    bool plane = layout_.x == 0., tilted = layout_.x != 1.;
    near = far = vec4(offset);
    if (tilted) {
        // Three signed bytes, after the step byte if there is one.
        uint packed_ = plane ? (head >> 16u) | (tail << 16u) : (head >> 24u) | (tail << 8u);
        vec3 slope = vec3((ivec3(packed_) << ivec3(24, 16, 8)) >> 24) * l.width / 64.;
        vec4 x = vec4(0., 1., 0., 1.), y = vec4(0., 0., 1., 1.);
        near += dot(slope, cell - .5 * l.cells) + slope.x * x + slope.y * y;
        far = near + slope.z;
    }
    if (plane) return;
    float size = texelFetch(layouts, ivec2((head >> 16u) & 255u, 0), 0).w;
    uint bits = uint(layout_.y), n = uint(l.cells) + 1u, mask = (1u << bits) - 1u;
    uint samples = 8u * (l.at + (tilted ? 6u : 3u));
    uvec3 i = uvec3(cell);
    uint base = i.x + n * (i.y + n * i.z);
    uvec4 row = uvec4(base, base + n, base + n * n, base + n * n + n);
    vec2 pairs[4];
    for (int k = 0; k < 4; ++k) {
        uint two = bitsAt(samples + row[k] * bits);
        pairs[k] = vec2(two & mask, (two >> bits) & mask);
    }
    near += size * vec4(pairs[0], pairs[1]);
    far += size * vec4(pairs[2], pairs[3]);
}

float adaptive(vec3 p) {
    Run run = runAt(p);
    float sum = 0., total = 0.;
    for (uint i = 0u; i < run.count; ++i) {
        Leaf l = listed(run.first + i);
        vec3 x = (p - l.low) / l.width, w = weightsAt(l, x);
        float weight = w.x * w.y * w.z;
        if (weight == 0.) continue;
        vec3 cell = cellAt(l, x);
        vec4 near, far;
        cornersOf(l, cell, near, far);
        sum += weight * interpolate8(near, far, x - cell);
        total += weight;
    }
    return sum / total;
}

// Where the ray next meets a cell boundary or a bend in a weight, counted in cells.
// Bends are a quarter of a cell from the leaf's faces, on both sides.
vec3 nextBend(vec3 x, float n, vec3 ahead) {
    vec3 y = mix(n - x, x, ahead), c = floor(y) + 1.;
    vec3 last = mix(vec3(n + .25), vec3(n - .25), lessThan(y, vec3(n - .25)));
    vec3 bend = mix(last, c, lessThan(c, vec3(n)));
    bend = mix(bend, vec3(.25), lessThan(y, vec3(.25)));
    return mix(n - bend, bend, ahead);
}

// A product of three straight lines as a cubic in Bernstein form.
vec4 cubicOf(vec3 a, vec3 b) {
    return vec4(a.x * a.y * a.z,
                (b.x * a.y * a.z + a.x * b.y * a.z + a.x * a.y * b.z) / 3.,
                (a.x * b.y * b.z + b.x * a.y * b.z + b.x * b.y * a.z) / 3., b.x * b.y * b.z);
}

// A trilinear cell along the line from a to b, in the same form.
vec4 cubicIn(vec4 near, vec4 far, vec3 a, vec3 b) {
    vec4 p = mix(near, far, a.z), q = mix(near, far, b.z);
    vec4 r = vec4(mix(p.xy, p.zw, a.y), mix(p.xy, p.zw, b.y));
    vec4 s = vec4(mix(q.xy, q.zw, a.y), mix(q.xy, q.zw, b.y));
    // By y and z of the end that each value uses: aa, ba, ab, bb.
    vec4 low = vec4(r.xz, s.xz), rise = vec4(r.yw, s.yw) - low;
    vec4 atA = low + rise * a.x, atB = low + rise * b.x;
    return vec4(atA.x, (atB.x + atA.y + atA.z) / 3., (atA.w + atB.y + atB.z) / 3., atB.w);
}

// The part of a Bernstein polynomial between two fractions.
void restrict_(inout float c[7], float from, float to) {
    for (int r = 1; r < 7; ++r) {
        for (int i = 6; i >= r; --i) c[i] = mix(c[i - 1], c[i], to);
    }
    from /= to;
    for (int r = 1; r < 7; ++r) {
        for (int i = 0; i < 7 - r; ++i) c[i] = mix(c[i], c[i + 1], from);
    }
}

float polynomial(float c[7], float x) {
    float y = 1. - x, x2 = x * x, x3 = x2 * x;
    return ((((((c[0] * y + 6. * c[1] * x) * y + 15. * c[2] * x2) * y + 20. * c[3] * x3) * y +
              15. * c[4] * x2 * x2) * y + 6. * c[5] * x2 * x3) * y) + c[6] * x3 * x3;
}

// The first fraction where the polynomial drops below zero, or -1. The curve lies
// between its lowest and highest coefficient, and it has at most as many roots as the
// coefficients have changes of sign. A part with neither answer is halved. If one is still
// open below 1/1000 of the piece, or after 64 steps, its start counts as the answer.
float firstBelow(float c[7]) {
    float from = 0., size = 1.;
    float part[7] = c;
    for (int step_ = 0; step_ < 64; ++step_) {
        if (part[0] < 0.) return from;
        int changes = 0;
        for (int i = 1; i < 7; ++i) changes += int((part[i] < 0.) != (part[i - 1] < 0.));
        if (changes == 0) {
            from += size;
            if (from >= 1.) return -1.;
            size = min(2. * size, 1. - from);
            part = c;
            restrict_(part, from, from + size);
        } else if (changes == 1) {
            float low = 0., high = 1.;
            for (int i = 0; i < 14; ++i) {
                float mid = .5 * (low + high);
                if (polynomial(part, mid) < 0.) high = mid;
                else low = mid;
            }
            return from + size * high;
        } else if (size < 1e-3) {
            return from;
        } else {
            size *= .5;
            restrict_(part, 0., .5);
        }
    }
    return from;
}

// Between two bends, the weights along the ray are products of straight lines and each
// leaf is one trilinear cell. The sum of weight times value is then a polynomial
// of degree six. It has the sign of the field, because the total weight is positive. So
// the search takes no sample steps along the ray. It is limited by float arithmetic, a
// distance of 1e-5 at boundaries and the cutoffs in firstBelow.
float adaptiveWalk(vec3 origin, vec3 ray, vec3 inverse, float t, float end) {
    vec3 ahead = step(0., ray);
    for (int piece = 0; piece < 2048 && t < end; ++piece) {
        // Look up what lies just beyond the boundary.
        vec3 p = clamp(origin + ray * (t + 1e-5), -1., 1.);
        Run run = runAt(p);
        vec3 leave = (run.low + ahead * run.width - origin) * inverse;
        float next = min(min(leave.x, min(leave.y, leave.z)), end);
        if (!run.clear && next > t) {
            for (uint i = 0u; i < run.count; ++i) {
                Leaf l = listed(run.first + i);
                vec3 x = (p - l.low) / l.width;
                vec3 enter = mix(vec3(l.cells + .25), vec3(-.25), ahead);
                vec3 passed = mix(enter - x, x - enter, ahead);
                bool inside = all(greaterThan(passed, vec3(0.)));
                vec3 bend = inside ? nextBend(x, l.cells, ahead) : enter;
                vec3 at = (l.low + bend * l.width - origin) * inverse;
                // A leaf that is still ahead starts when the last axis comes in reach.
                float event = inside ? min(at.x, min(at.y, at.z)) : max(at.x, max(at.y, at.z));
                if (event > t + 1e-5) next = min(next, event);
            }
            float c[7] = float[7](0., 0., 0., 0., 0., 0., 0.);
            vec3 start = origin + ray * t, stop = origin + ray * next;
            for (uint i = 0u; i < run.count; ++i) {
                Leaf l = listed(run.first + i);
                vec3 a = (start - l.low) / l.width, b = (stop - l.low) / l.width;
                vec3 middle = .5 * (a + b), present = weightsAt(l, middle);
                if (present.x * present.y * present.z == 0.) continue;
                vec4 near, far;
                vec3 inner = cellAt(l, middle);
                cornersOf(l, inner, near, far);
                vec4 v = cubicIn(near, far, a - inner, b - inner);
                vec4 w = cubicOf(weightsAt(l, a), weightsAt(l, b));
                c[0] += w.x * v.x;
                c[1] += .5 * (w.x * v.y + w.y * v.x);
                c[2] += .2 * (w.x * v.z + 3. * w.y * v.y + w.z * v.x);
                c[3] += .05 * (w.x * v.w + 9. * (w.y * v.z + w.z * v.y) + w.w * v.x);
                c[4] += .2 * (w.y * v.w + 3. * w.z * v.z + w.w * v.y);
                c[5] += .5 * (w.z * v.w + w.w * v.z);
                c[6] += w.w * v.w;
            }
            float found = firstBelow(c);
            if (found >= 0.) return t + found * (next - t);
        }
        t = max(next, t + 1e-5);
    }
    return -1.;
}

// The region is one cell of the 8³ grid in codec.js. The outline is the leaf's.
float cellCost(vec3 p, out vec3 uv, out float width) {
    Run run = runAt(p);
    float deepest = -1.;
    for (uint i = 0u; i < run.count; ++i) {
        Leaf l = listed(run.first + i);
        float side = l.width * l.cells;
        vec3 u = (p - l.low) / side, inside = min(u, 1. - u);
        float depth = min(inside.x, min(inside.y, inside.z));
        if (depth > deepest) {
            deepest = depth;
            uv = u;
            width = side;
        }
    }
    ivec3 region = clamp(ivec3(floor(p * 4.)) + 4, ivec3(0), ivec3(7));
    return texelFetch(costs, region, 0).r;
}
