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
    float v = log2(bytes / 20.);
    return mix(mix(mix(blue, green, smoothstep(0.,3.1,v)),
               yellow,smoothstep(3.1,4.,v)),red,smoothstep(4.,5.4,v));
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
    bool hit = false;
    float previous = t;
    for (int i=0; i<100; ++i) {
        if (t > end) break;
        float d = field(origin + ray*t);
        if (d < .0006) {
            hit = true;
            break;
        }
        previous = t;
        t += clamp(.83*d,.001,.19);
    }
    if (!hit) {
        pixel = vec4(0.);
        return;
    }
    // A jump between two independently fitted cells can overshoot a crossing.
    for (int i=0; i<(preview ? 2 : 5); ++i) {
        float mid = (previous+t)*.5;
        if (field(origin + ray*mid) > .0006) previous = mid;
        else t = mid;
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
        float width, bytes;
        locate(p,uv,width,bytes);
        // Scale the grid pen by the projection of each plane onto the surface.
        vec3 tangent = sqrt(max(1. - n*n,vec3(.024)));
        vec3 border = min(uv,1.-uv) * width / tangent;
        float edge = min(border.x,min(border.y,border.z));
        float line = smoothstep(.08*pitch,1.04*pitch,edge);
        color = costColor(bytes) * (.73 + .12*sky + .28*key*visibility);
        color = mix(vec3(.03,.085,.16),color,.1+.9*line);
        color += .1*gloss*visibility;
    }
    color *= (.68 + .32*ao) * (.83 + .17*visibility);
    pixel = vec4(color,1.);
}
