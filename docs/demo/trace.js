"use strict";

// Camera and sampling are also used by the offline C++ comparison.
function rayCamera(model, azimuth, elevation, width) {
    const radians = Math.PI / 180;
    const a = azimuth * radians;
    const b = elevation * radians;
    const roll = -12 * radians;
    const height = (width * 2) / 3;
    const mix = (u, v, c, s) => u.map((x, i) => x * c + v[i] * s);
    const [x, y, z] = model.axes;
    const radial = mix(x, y, Math.cos(a), Math.sin(a));
    const side = mix(x, y, -Math.sin(a), Math.cos(a));
    const up = mix(radial, z, -Math.sin(b), Math.cos(b));
    const direction = mix(radial, z, -Math.cos(b), -Math.sin(b));
    const radius = model.radius + (model.inner ? 0 : model.half);
    const halfHeight =
        model.radius * Math.hypot(Math.sin(b) * Math.cos(roll), Math.sin(roll)) +
        model.half * (model.inner ? Math.abs(Math.cos(b)) : 1);
    const pitch = 2.34 * Math.max(radius / width, halfHeight / height);
    const right = mix(side, up, Math.cos(roll), Math.sin(roll)).map((v) => v * pitch);
    const down = mix(side, up, Math.sin(roll), -Math.cos(roll)).map((v) => v * pitch);
    const corner = model.centre.map(
        (v, i) =>
            v - 2 * direction[i] - (right[i] * (width - 1)) / 2 - (down[i] * (height - 1)) / 2,
    );
    return { width, height, corner, right, down, direction };
}

// Self-contained so a Blob worker can run from file: as well as GitHub Pages.
function rayWorker() {
    const clamp = (x) => Math.max(-1, Math.min(1, x));
    const cache = new Map();

    function decode(key, field) {
        const raw = atob(field.data);
        const bytes = new Uint8Array(raw.length);
        for (let i = 0; i < raw.length; ++i) bytes[i] = raw.charCodeAt(i);
        const f = new Float32Array(bytes.buffer);
        const words = new Uint32Array(bytes.buffer);
        const n = field.n;

        function blend(i, j, k, x, y, z) {
            const a = 1 - x,
                b = 1 - y,
                c = 1 - z;
            return (
                f[i] * a * b * c +
                f[i + 1] * x * b * c +
                f[i + j] * a * y * c +
                f[i + j + 1] * x * y * c +
                f[i + k] * a * b * z +
                f[i + k + 1] * x * b * z +
                f[i + k + j] * a * y * z +
                f[i + k + j + 1] * x * y * z
            );
        }
        function grid(x, y, z) {
            const scale = (n - 1) / 2;
            const u = (x + 1) * scale,
                v = (y + 1) * scale,
                w = (z + 1) * scale;
            const i = Math.min(u | 0, n - 2),
                j = Math.min(v | 0, n - 2),
                k = Math.min(w | 0, n - 2);
            return blend(i + n * (j + n * k), n, n * n, u - i, v - j, w - k);
        }
        function packed(x, y, z) {
            // Descriptors are tagged byte offsets. The upper child owns the split plane.
            let d = words[0],
                a = -1,
                b = -1,
                c = -1,
                size = 2;
            while (!(d & 3)) {
                size *= 0.5;
                let child = 0;
                if (x >= a + size) {
                    a += size;
                    child += 1;
                }
                if (y >= b + size) {
                    b += size;
                    child += 2;
                }
                if (z >= c + size) {
                    c += size;
                    child += 4;
                }
                d = words[(d >>> 2) + child];
            }
            return blend(d >>> 2, 2, 4, (x - a) / size, (y - b) / size, (z - c) / size);
        }
        cache.set(key, n ? grid : packed);
    }

    function reference(model) {
        const { centre, axes, inner, radius, half } = model;
        if (!inner) return (x, y, z) => Math.hypot(Math.hypot(x, y) - radius, z) - half;
        const [a, b, c] = axes;
        return (x, y, z) => {
            x -= centre[0];
            y -= centre[1];
            z -= centre[2];
            const u = x * a[0] + y * a[1] + z * a[2];
            const v = x * b[0] + y * b[1] + z * b[2];
            const w = x * c[0] + y * c[1] + z * c[2];
            const r = Math.sqrt(u * u + v * v);
            const p = Math.max(r - radius, inner - r),
                q = Math.abs(w) - half;
            return p > 0 && q > 0 ? Math.sqrt(p * p + q * q) : Math.max(p, q);
        };
    }

    self.onmessage = ({ data: { key, field, model, camera, verify } }) => {
        if (!cache.has(key)) decode(key, field);
        const exact = reference(model),
            sample = cache.get(key);
        const { width, height, corner, right, down, direction } = camera;
        const [dx, dy, dz] = direction;
        const count = width * height;
        const normals = new Uint8Array(count * 8);
        const depths = verify ? new Float64Array(count * 2) : null;
        let missed = 0,
            extra = 0,
            hits = 0;

        function march(query, x, y, z, start, end, truth) {
            let t = start;
            const limit = truth ? 32768 : 2048;
            const epsilon = truth ? 1e-10 : 1e-5;
            for (let j = 0; j < limit && t <= end; ++j) {
                const distance = query(clamp(x + dx * t), clamp(y + dy * t), clamp(z + dz * t));
                if (distance <= epsilon) return t;
                t += 0.8 * distance;
            }
            return -1;
        }

        function normal(query, x, y, z, offset) {
            const h = 0.0015;
            const u = query(x + h, y, z) - query(x - h, y, z);
            const v = query(x, y + h, z) - query(x, y - h, z);
            const w = query(x, y, z + h) - query(x, y, z - h);
            const scale = 127 / (Math.sqrt(u * u + v * v + w * w) || 1);
            normals[offset] = 128 + Math.round(scale * u);
            normals[offset + 1] = 128 + Math.round(scale * v);
            normals[offset + 2] = 128 + Math.round(scale * w);
            normals[offset + 3] = 255;
        }

        for (let j = 0; j < height; ++j) {
            for (let i = 0; i < width; ++i) {
                const index = i + j * width;
                const x = corner[0] + right[0] * i + down[0] * j;
                const y = corner[1] + right[1] * i + down[1] * j;
                const z = corner[2] + right[2] * i + down[2] * j;
                let start = 0,
                    end = 5;
                for (let k = 0; k < 3; ++k) {
                    const p = k === 0 ? x : k === 1 ? y : z;
                    const d = direction[k];
                    if (d === 0) {
                        if (Math.abs(p) > 1) end = -1;
                    } else {
                        const lo = (-1 - p) / d,
                            hi = (1 - p) / d;
                        start = Math.max(start, Math.min(lo, hi));
                        end = Math.min(end, Math.max(lo, hi));
                    }
                }
                const a = march(exact, x, y, z, start, end, true);
                const b = march(sample, x, y, z, start, end, false);
                if (verify) {
                    depths[index * 2] = a;
                    depths[index * 2 + 1] = b;
                }
                if (a >= 0) normal(exact, x + dx * a, y + dy * a, z + dz * a, index * 4);
                const offset = (count + index) * 4;
                if (b >= 0) {
                    ++hits;
                    normal(sample, x + dx * b, y + dy * b, z + dz * b, offset);
                }
                if (a >= 0 && b < 0) {
                    ++missed;
                    normals[offset + 3] = 85;
                } else if (a < 0 && b >= 0) {
                    ++extra;
                    normals[offset + 3] = 170;
                }
            }
        }
        self.postMessage(
            { normals, camera, missed, extra, hits, depths },
            verify ? [normals.buffer, depths.buffer] : [normals.buffer],
        );
    };
}
