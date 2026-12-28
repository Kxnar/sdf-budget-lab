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

// The first point on the ray with a value below zero, or -1. Each method has its own
// search, which solves for the crossing in each piece of the ray, without sample steps.
float walk(vec3 origin, vec3 ray, vec3 inverse, float t, float end) {
    if (useGrid) return gridWalk(origin, ray, inverse, t, end);
    return adaptiveWalk(origin, ray, inverse, t, end);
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
    vec2 e = vec2(.026,0.);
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
    t = walk(origin, ray, inv, max(t, 0.), end);
    if (t < 0.) {
        pixel = vec4(0.);
        return;
    }
    vec3 p = origin + t*ray;
    vec3 n = normalAt(p);
    // A soft light from the upper left. It wraps around the object, so faces that point
    // in different directions have different tones. No highlights.
    vec3 light = camera * normalize(vec3(-.5,.72,.48));
    float facing = pow(.5 + .5*dot(n,light), 1.8);
    float open = mix(.7, 1., shadow(p+n*.025,light));
    float ao = clamp(field(p + n*.114)/.114,.15,1.);
    float edge = pow(1. - max(0.,dot(n,-ray)), 3.);
    float tone = (.11 + .68*facing*open) * (.62 + .38*ao) * (1. - .2*edge);
    vec3 color = tone * vec3(.97,.99,1.025);
    if (mode == 1) {
        vec3 uv;
        float width;
        float bytes = cellCost(clamp(p + 1e-5*ray, -1., 1.), uv, width);
        // Scale the grid pen by the projection of each plane onto the surface.
        vec3 tangent = sqrt(max(1. - n*n,vec3(.024)));
        vec3 border = min(uv,1.-uv) * width / tangent;
        float nearest = min(border.x,min(border.y,border.z));
        float line = smoothstep(.08*pitch,1.04*pitch,nearest);
        color = costColor(bytes) * (.74 + .45*tone);
        color = mix(vec3(.03,.085,.16),color,.1+.9*line);
    }
    pixel = vec4(color,1.);
}
