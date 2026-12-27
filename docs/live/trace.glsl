uniform mat3 camera;
uniform vec2 size;
uniform float zoom;
uniform float shift;
uniform float divider;
uniform int mode;
uniform bool preview;
out vec4 pixel;
bool useGrid;

float field(vec3 p) {
    return useGrid ? uniformGrid(p) : adaptive(p);
}

// Walk the ray through the cells of the chosen field. Along a ray, a trilinear
// cell is a cubic, so its first crossing can be found without stepping. A hit is
// the first point with a value below zero. No step can jump over a thin part.
// `face` is set when a cell starts inside: its neighbour disagrees at that face.
float walk(vec3 origin, vec3 ray, vec3 inverse, float t, float end, out vec3 face) {
    face = vec3(0.);
    vec3 entered = vec3(0.);
    for (int i = 0; i < 512 && t < end; ++i) {
        // Look up the cell just beyond the boundary.
        vec3 uv, p = clamp(origin + ray * (t + 1e-5), -1., 1.);
        Cell c;
        if (useGrid) c = gridCell(p, uv);
        else c = adaptiveCell(p, uv);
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
            if (f.x < 0.) {
                face = entered;
                return t;
            }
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
        entered = step(leave, vec3(next));
        t = max(next, t + 1e-5);
    }
    return -1.;
}

float shadow(vec3 p, vec3 light) {
    float t = .04, visibility = 1.;
    for (int i=0; i<(preview ? 6 : 18); ++i) {
        vec3 q = p + t * light;
        if (any(greaterThan(abs(q), vec3(1.)))) break;
        float d = field(q);
        visibility = min(visibility, 4.5 * d / t);
        if (visibility < .02) break;
        t += clamp(d, .026, .19);
    }
    return smoothstep(0., 1., visibility);
}

vec3 normalAt(vec3 p) {
    vec2 e = vec2(.034,0.);
    vec3 n = vec3(field(p + e.xyy) - field(p - e.xyy),
                  field(p + e.yxy) - field(p - e.yxy),
                  field(p + e.yyx) - field(p - e.yyx));
    return normalize(n + vec3(1e-8));
}

vec3 costColor(float bytes) {
    vec3 blue = vec3(.125,.29,.65), green = vec3(.06,.76,.77);
    vec3 yellow = vec3(1.,.825,.37), red = vec3(1.,.29,.145);
    // One colour every two doublings, from 16 bytes to 1,024.
    float v = log2(max(bytes, 16.) / 16.);
    return mix(mix(mix(blue, green, smoothstep(0.,2.,v)),
               yellow,smoothstep(2.,4.,v)),red,smoothstep(4.,6.,v));
}

void main() {
    useGrid = mode == 2 && gl_FragCoord.x > size.x * divider;
    float pitch = zoom / min(size.x, size.y);
    vec2 plane = (gl_FragCoord.xy - size * .5) * pitch;
    plane.y += shift;
    vec3 origin = camera * vec3(plane, 1.9);
    vec3 ray = -camera[2];
    vec3 inv = 1. / mix(ray, vec3(1e-8), lessThan(abs(ray), vec3(1e-8)));
    vec3 a = (-1. - origin) * inv, b = (1. - origin) * inv;
    vec3 entry = min(a,b), exitT = max(a,b);
    float t = max(entry.x,max(entry.y,entry.z));
    float end = min(exitT.x,min(exitT.y,exitT.z));
    vec3 face;
    t = walk(origin, ray, inv, max(t, 0.), end, face);
    if (t < 0.) {
        pixel = vec4(0.);
        return;
    }
    vec3 p = origin + t*ray;
    vec3 n = normalAt(p);
    vec3 light = camera * normalize(vec3(-.53,.84,.54));
    float key = max(dot(n,light),0.);
    float visibility = shadow(p+n*.025,light);
    float ao = clamp(field(p + n*.114)/.114,.15,1.);
    float sky = .5 + .5*dot(n,camera[1]);
    float rim = pow(1. - max(0.,dot(n,-ray)), 3.);
    float gloss = pow(max(0.,dot(n,normalize(light-ray))),22.);
    vec3 color = vec3(.052,.109,.32) + vec3(.085,.185,.45)*sky;
    color += vec3(.075,.165,.34) * key * visibility;
    color += vec3(.34,.37,.32) * gloss * visibility;
    color += vec3(.11,.175,.27) * rim * (.4 + .6*sky);
    color += vec3(.085,.095,.13) * pow(1.-sky,4.);
    if (mode == 1) {
        vec3 uv;
        float width;
        float bytes = cellCost(clamp(p + 1e-5*ray, -1., 1.), uv, width);
        // Scale the grid pen by the projection of each plane onto the surface.
        vec3 tangent = sqrt(max(1. - n*n,vec3(.024)));
        // On a face where two cells disagree, draw only that face's own outline.
        vec3 border = min(uv,1.-uv) * width / tangent + 9.*face;
        float edge = min(border.x,min(border.y,border.z));
        float line = smoothstep(.08*pitch,1.04*pitch,edge);
        color = costColor(bytes) * (.73 + .12*sky + .28*key*visibility);
        color = mix(vec3(.03,.085,.16),color,.1+.9*line);
        color += .1*gloss*visibility;
    }
    color *= (.68 + .32*ao) * (.83 + .17*visibility);
    pixel = vec4(color,1.);
}
