// Translucent curved 3D mesh / sheet layers (e.g. a 3D Galactic warp sheet).
//
// Each batch is an indexed triangle mesh with smooth vertex normals and a
// packed attribute vector (scalar value, surface uv.x, surface uv.y, edge).
// Rendering uses a depth pre-pass followed by a double-sided shaded color
// pass so a curved translucent sheet never shows self-overlap artifacts when
// viewed edge-on, then clears the depth buffer so star clusters and lines
// drawn afterwards stay completely unoccluded.

import { createProgram, createBuffer, createVAO } from "../engine/gl.js";
import { frameOffset } from "../engine/frames.js";
import { parseColor } from "../core/color.js";

const DEPTH_VERT = `
layout(location = 0) in vec3 aPos;
layout(location = 2) in vec4 aAttr;
uniform mat4 uViewProj;
uniform vec3 uPivot;
uniform vec3 uCenter;
uniform float uAngle;
out float vEdge;

void main() {
  vec3 rel = aPos - uPivot;
  float ca = cos(uAngle), sa = sin(uAngle);
  vec3 p = vec3(ca * rel.x - sa * rel.y, sa * rel.x + ca * rel.y, rel.z) + uCenter;
  gl_Position = uViewProj * vec4(p, 1.0);
  vEdge = aAttr.w;
}
`;

const DEPTH_FRAG = `
in float vEdge;
out vec4 outColor;
void main() {
  if (vEdge < 0.01) discard;
  outColor = vec4(0.0);
}
`;

const VERT = `
layout(location = 0) in vec3 aPos;
layout(location = 1) in vec3 aNormal;
layout(location = 2) in vec4 aAttr;   // value (z_warp), uv.x (R_kpc), uv.y (phi_deg), edge
uniform mat4 uViewProj;
uniform vec3 uPivot;
uniform vec3 uCenter;
uniform float uAngle;
out vec3 vWorldPos;
out vec3 vNormal;
out float vValue;
out vec2 vUv;
out float vEdge;

void main() {
  vec3 rel = aPos - uPivot;
  float ca = cos(uAngle), sa = sin(uAngle);
  vec3 rotP = vec3(ca * rel.x - sa * rel.y, sa * rel.x + ca * rel.y, rel.z);
  vec3 worldPos = rotP + uCenter;
  vec3 rotN = vec3(ca * aNormal.x - sa * aNormal.y, sa * aNormal.x + ca * aNormal.y, aNormal.z);
  gl_Position = uViewProj * vec4(worldPos, 1.0);
  vWorldPos = worldPos;
  vNormal = rotN;
  vValue = aAttr.x;
  vUv = aAttr.yz;
  vEdge = aAttr.w;
}
`;

const FRAG = `
in vec3 vWorldPos;
in vec3 vNormal;
in float vValue;
in vec2 vUv;
in float vEdge;
uniform sampler2D uLut;
uniform int uUseLut;
uniform vec3 uColor;
uniform vec2 uRange;
uniform vec3 uEye;
uniform float uOpacity;
uniform float uGridOpacity;
uniform float uContourOpacity;
uniform vec3 uGridSpacing;   // (dR_kpc, dPhi_deg, dVal_pc)
uniform float uSolarR;
uniform float uWarpOnsetR;
out vec4 outColor;

float gridLine(float coord, float spacing, float widthPx) {
  if (spacing <= 0.0) return 0.0;
  float fw = max(fwidth(coord), 1e-6);
  float d = abs(fract(coord / spacing + 0.5) - 0.5) * spacing;
  float px = d / fw;
  return 1.0 - smoothstep(max(widthPx - 0.55, 0.0), widthPx + 0.65, px);
}

float singleLine(float coord, float target, float widthPx) {
  float fw = max(fwidth(coord), 1e-6);
  float px = abs(coord - target) / fw;
  return 1.0 - smoothstep(max(widthPx - 0.55, 0.0), widthPx + 0.65, px);
}

void main() {
  if (vEdge < 0.01) discard;
  vec3 N = normalize(gl_FrontFacing ? vNormal : -vNormal);
  vec3 V = normalize(uEye - vWorldPos);

  // Soft two-sided studio lighting + gentle Fresnel rim so 3D warp slopes read
  // cleanly from face-on, oblique and edge-on angles.
  vec3 L1 = normalize(vec3(0.32, -0.45, 0.84));
  vec3 L2 = normalize(vec3(-0.55, 0.40, -0.73));
  float diff1 = max(dot(N, L1), 0.0);
  float diff2 = max(dot(N, L2), 0.0);
  float ndv = abs(dot(N, V));
  float fresnel = pow(clamp(1.0 - ndv, 0.0, 1.0), 2.2);
  float shade = 0.62 + 0.34 * diff1 + 0.14 * diff2;

  float s = clamp((vValue - uRange.x) / max(uRange.y - uRange.x, 1e-6), 0.0, 1.0);
  vec3 baseCol = uUseLut == 1 ? texture(uLut, vec2(0.01 + 0.98 * s, 0.5)).rgb : uColor;
  vec3 col = baseCol * shade + vec3(0.18, 0.22, 0.28) * fresnel * 0.45;

  // Screen-space anti-aliased polar grid (rings + spokes) & iso-height contours.
  float rKpc = vUv.x;
  float phiDeg = vUv.y;
  float ring = gridLine(rKpc, uGridSpacing.x, 0.95);
  float spokeFade = smoothstep(1.2, 3.6, rKpc);
  float spoke = gridLine(phiDeg, uGridSpacing.y, 0.85) * spokeFade;
  float solarRing = uSolarR > 0.0 ? singleLine(rKpc, uSolarR, 1.35) : 0.0;
  float gridMask = max(max(ring, spoke) * 0.72, solarRing);

  float warpZone = uWarpOnsetR > 0.0 ? smoothstep(uWarpOnsetR + 0.15, uWarpOnsetR + 0.85, rKpc) : 1.0;
  float iso = gridLine(vValue, uGridSpacing.z, 1.0) * warpZone;
  float nodeLine = singleLine(vValue, 0.0, 1.35) * warpZone;
  float contourMask = max(iso * 0.78, nodeLine);

  float gA = gridMask * uGridOpacity;
  float cA = contourMask * uContourOpacity;
  float lineA = max(gA, cA);

  vec3 gridCol = mix(vec3(0.76, 0.84, 0.94), vec3(1.0, 0.92, 0.68), solarRing);
  vec3 contourCol = mix(vec3(0.96, 0.98, 1.0), vec3(0.88, 0.96, 1.0), nodeLine);
  vec3 lineCol = cA >= gA ? contourCol : gridCol;

  float fillA = uOpacity * (0.86 + 0.28 * fresnel);
  float totalA = clamp(fillA + lineA * (1.0 - fillA * 0.65), 0.0, 0.96) * vEdge;
  if (totalA < 0.002) discard;

  float lineMix = clamp(lineA / max(fillA + lineA, 1e-4), 0.0, 1.0);
  vec3 finalCol = mix(col, lineCol, lineMix * 0.85);
  outColor = vec4(finalCol * totalA, totalA);
}
`;

const finite = (v, fb) => (v !== null && v !== undefined && v !== "" && Number.isFinite(Number(v)) ? Number(v) : fb);

/**
 * A curved mesh trace's display settings: authored defaults (`trace.mesh`)
 * overlaid with user edits from `state.traces[key]`.
 */
export function meshStyle(trace, ts = {}) {
  const M = trace.mesh || {};
  const [lo, hi] = M.valueRange || [-1000, 1000];
  const colormap = ts.colormap || M.colormap || null;
  const mode = ts.colorMode || (M.fixedColor || !M.colormap ? "fixed" : "by_value");
  return {
    byValue: mode === "by_value" && !!colormap,
    colormap,
    color: ts.color || trace.color,
    range: [finite(ts.cmin, lo), finite(ts.cmax, hi)],
    gridOpacity: Math.min(Math.max(finite(ts.meshGridOpacity, M.gridOpacity ?? 0.45), 0), 1),
    contourOpacity: Math.min(Math.max(finite(ts.meshContourOpacity, M.contourOpacity ?? 0.50), 0), 1),
    precess: ts.meshPrecess !== undefined ? !!ts.meshPrecess : !!M.precessDefault,
  };
}

export class MeshesLayer {
  /** `cmaps`: the figure's colormap textures by name (shared with volumes). */
  constructor(gl, { cmaps } = {}) {
    this.gl = gl;
    // Draw after flat images (5) and volumes (10), before lines (20) and points (30).
    this.order = 15;
    this.batches = [];
    this.byKey = new Map();
    this.cmaps = cmaps || new Map();
    this.depthProgram = createProgram(gl, DEPTH_VERT, DEPTH_FRAG, { label: "mesh-depth" });
    this.program = createProgram(gl, VERT, FRAG, { label: "mesh" });
    this._center = [0, 0, 0];
    this.params = null;
  }

  /** `data`: {position, normal, attr, indices, center?}. */
  addTrace(trace, data) {
    const gl = this.gl;
    const M = trace.mesh;
    const V = M.vertices;
    const posBuf = createBuffer(gl, data.position.subarray(0, V * 3));
    const normBuf = createBuffer(gl, data.normal.subarray(0, V * 3));
    const attrBuf = createBuffer(gl, data.attr.subarray(0, V * 4));
    const idxBuf = gl.createBuffer();
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, idxBuf);
    gl.bufferData(gl.ELEMENT_ARRAY_BUFFER, data.indices, gl.STATIC_DRAW);
    gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, null);
    const vao = createVAO(gl, [
      { loc: 0, buffer: posBuf, size: 3 },
      { loc: 1, buffer: normBuf, size: 3 },
      { loc: 2, buffer: attrBuf, size: 4 },
    ], idxBuf);
    const batch = {
      key: trace.key,
      trace,
      indexCount: data.indices.length,
      vao,
      buffers: [posBuf, normBuf, attrBuf, idxBuf],
      centers: data.center || null,
      pivot: M.pivot || [0, 0, 0],
    };
    this.batches.push(batch);
    this.byKey.set(trace.key, batch);
    return batch;
  }

  draw(frame) {
    const p = this.params;
    if (!p || !this.batches.length) return;
    const gl = this.gl;
    const cam = frame.camera;
    let drewAny = false;

    for (const b of this.batches) {
      const style = p.styles.get(b.key);
      if (!style || !style.visible || style.presence <= 0.001) continue;
      const M = b.trace.mesh;
      const ms = style.mesh || meshStyle(b.trace);
      const opacity = (b.trace.opacity ?? 0.34) * style.opacityScale * style.presence;
      if (opacity <= 0.002 && ms.gridOpacity <= 0.002 && ms.contourOpacity <= 0.002) continue;

      const center = b.centers ? frameOffset(b.centers, p.frame, this._center) : b.pivot;
      const angle = ms.precess && M.precessionRate ? M.precessionRate * (p.time || 0) : 0;

      // Pass 1: depth pre-pass so self-overlapping folds never double-blend.
      gl.enable(gl.DEPTH_TEST);
      gl.depthFunc(gl.LEQUAL);
      gl.depthMask(true);
      gl.disable(gl.CULL_FACE);
      gl.disable(gl.BLEND);
      gl.colorMask(false, false, false, false);
      const dp = this.depthProgram.use();
      dp.m4("uViewProj", cam.viewProj)
        .v3("uPivot", b.pivot[0], b.pivot[1], b.pivot[2])
        .v3("uCenter", center[0], center[1], center[2])
        .f("uAngle", angle);
      gl.bindVertexArray(b.vao);
      gl.drawElements(gl.TRIANGLES, b.indexCount, gl.UNSIGNED_INT, 0);

      // Pass 2: shaded translucent surface + anti-aliased grid and contours.
      gl.colorMask(true, true, true, true);
      gl.depthMask(false);
      gl.enable(gl.BLEND);
      gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
      const prog = this.program.use();
      const lut = ms.byValue ? this.cmaps.get(ms.colormap) || this.cmaps.get(M.colormap) : null;
      const c = parseColor(ms.color || b.trace.color);
      const sp = M.gridSpacing || [0, 0, 0];
      prog.m4("uViewProj", cam.viewProj)
        .v3("uPivot", b.pivot[0], b.pivot[1], b.pivot[2])
        .v3("uCenter", center[0], center[1], center[2])
        .f("uAngle", angle)
        .v3("uEye", cam.eye[0], cam.eye[1], cam.eye[2]);
      if (lut) prog.tex("uLut", lut);
      prog.i("uUseLut", lut ? 1 : 0)
        .v3("uColor", c[0], c[1], c[2])
        .v2("uRange", ms.range[0], ms.range[1])
        .f("uOpacity", Math.min(Math.max(opacity, 0), 1))
        .f("uGridOpacity", ms.gridOpacity * style.presence)
        .f("uContourOpacity", ms.contourOpacity * style.presence)
        .v3("uGridSpacing", sp[0] || 0, sp[1] || 0, sp[2] || 0)
        .f("uSolarR", M.solarRadiusKpc || 0)
        .f("uWarpOnsetR", M.warpOnsetKpc || 0);
      gl.drawElements(gl.TRIANGLES, b.indexCount, gl.UNSIGNED_INT, 0);
      drewAny = true;
    }

    gl.bindVertexArray(null);
    if (drewAny) {
      // Clear depth so subsequent lines/points stay fully visible over the translucent sheet.
      gl.depthMask(true);
      gl.clear(gl.DEPTH_BUFFER_BIT);
      gl.depthMask(false);
    }
  }

  dispose() {
    const gl = this.gl;
    for (const b of this.batches) {
      gl.deleteVertexArray(b.vao);
      b.buffers.forEach((x) => gl.deleteBuffer(x));
    }
    this.batches = [];
    this.byKey.clear();
    this.depthProgram.dispose();
    this.program.dispose();
  }
}
