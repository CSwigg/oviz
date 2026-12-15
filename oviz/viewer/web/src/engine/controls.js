// Pointer, wheel, touch and keyboard navigation with inertia.
//
// Galactic mode: drag orbits, right/Ctrl/two-finger drag pans, wheel and
// pinch zoom toward the cursor. Sky mode: drag grabs the sky (the point under
// the cursor stays under the cursor), wheel/pinch change the field of view.
// While the camera is anchored (see anchor.js) zooming keeps the orbit centre
// in the middle of the view instead, and panning moves the orbit centre
// within the anchor's frame (the camera stays anchored).

import { DEG, clamp } from "../core/math.js";
import { forwardFromAngles, PITCH_LIMIT } from "./camera.js";

// Narrowest field of view, in degrees (Controls.minFov).
const MIN_FOV = 0.005;

export class Controls {
  constructor(element, renderer, { onChange, onInteractStart, onInteractEnd, anchored } = {}) {
    this.el = element;
    this.renderer = renderer;
    this.camera = renderer.camera;
    this.onChange = onChange || (() => {});
    this.onInteractStart = onInteractStart || (() => {});
    this.onInteractEnd = onInteractEnd || (() => {});
    // Whether the camera is anchored (zoom then keeps the orbit centre).
    this.anchored = anchored || (() => false);
    this.mode = "galactic"; // "galactic" | "sky"
    this.enabled = true;
    this.minDistance = 1;
    this.maxDistance = 2e5;
    // Narrowest field of view (degrees). 0.005° is 18″ tall: about one screen
    // pixel per JWST NIRCam pixel, and as far as float32 star positions hold.
    this.minFov = MIN_FOV;
    this.maxFov = 130;
    this.rotateSpeed = 1;
    this.damping = 0.14;
    this.velocity = { yaw: 0, pitch: 0, panX: 0, panY: 0, zoom: 0 };
    this.pointers = new Map();
    this.gesture = null;
    this.autoOrbit = 0; // rad/s
    this.speed = 1; // scroll (and key) speed multiplier, as the classic setting
    this._lastMove = 0;
    this._bind();
  }

  _bind() {
    const el = this.el;
    el.style.touchAction = "none";
    el.addEventListener("pointerdown", (e) => this._down(e));
    // A middle press zooms: keep the browser from starting autoscroll.
    el.addEventListener("mousedown", (e) => { if (e.button === 1) e.preventDefault(); });
    el.addEventListener("pointermove", (e) => this._move(e));
    el.addEventListener("pointerup", (e) => this._up(e));
    el.addEventListener("pointercancel", (e) => this._up(e));
    el.addEventListener("lostpointercapture", (e) => this._up(e));
    el.addEventListener("wheel", (e) => this._wheel(e), { passive: false });
    el.addEventListener("contextmenu", (e) => e.preventDefault());
    this.renderer.beforeRender.push((now) => this._integrate(now));
  }

  get pose() {
    return this.camera.pose;
  }

  stop() {
    const v = this.velocity;
    v.yaw = v.pitch = v.panX = v.panY = v.zoom = 0;
  }

  _down(e) {
    if (!this.enabled) return;
    try { this.el.setPointerCapture?.(e.pointerId); } catch (_) { /* a synthetic or finished pointer */ }
    this.pointers.set(e.pointerId, { x: e.clientX, y: e.clientY, button: e.button, shift: e.shiftKey });
    this.stop();
    this._startGesture(e);
    this.onInteractStart(e);
  }

  _startGesture(e) {
    const pts = [...this.pointers.values()];
    if (pts.length >= 2) {
      const [a, b] = pts;
      const cx = (a.x + b.x) / 2, cy = (a.y + b.y) / 2;
      this.gesture = {
        kind: "pinch",
        dist: Math.hypot(a.x - b.x, a.y - b.y),
        cx, cy,
        sx: cx, sy: cy, // where the fingers started (anchored pinches ignore small drift)
      };
    } else if (pts.length === 1) {
      const p = pts[0];
      // Right-drag and Ctrl/⌘-drag pan; Shift+drag is the lasso (classic).
      const pan = p.button === 2 || (e && (e.ctrlKey || e.metaKey));
      // Middle-drag zooms (OrbitControls' dolly button in the classic viewer).
      const dolly = p.button === 1;
      this.gesture = { kind: dolly ? "dolly" : pan && this.mode !== "sky" ? "pan" : "rotate", x: p.x, y: p.y, sx: p.x, sy: p.y };
    } else {
      this.gesture = null;
    }
  }

  _move(e) {
    const p = this.pointers.get(e.pointerId);
    if (!p || !this.enabled) return;
    const dt = Math.max(1, performance.now() - (this._lastMove || 0));
    this._lastMove = performance.now();
    const dx = e.clientX - p.x;
    const dy = e.clientY - p.y;
    p.x = e.clientX;
    p.y = e.clientY;
    const g = this.gesture;
    if (!g) return;
    this.renderer.markInteraction();
    if (g.kind === "pinch") {
      const pts = [...this.pointers.values()];
      if (pts.length < 2) return;
      const [a, b] = pts;
      const dist = Math.hypot(a.x - b.x, a.y - b.y);
      const cx = (a.x + b.x) / 2, cy = (a.y + b.y) / 2;
      const factor = g.dist > 0 ? g.dist / dist : 1;
      this.zoomAt(factor, cx, cy);
      if (this.mode === "sky") this.lookDrag(cx - g.cx, cy - g.cy);
      // Anchored, a pinch only zooms: the fingers' centre wanders a little in
      // any pinch, so only a deliberate two-finger drag pans (and frees).
      else if (!this.anchored() || Math.hypot(cx - g.sx, cy - g.sy) > 32) this.pan(cx - g.cx, cy - g.cy);
      g.dist = dist; g.cx = cx; g.cy = cy;
    } else if (g.kind === "dolly") {
      // Drag down to zoom out, up to zoom in, about where the drag began.
      const rect = this.el.getBoundingClientRect();
      this.zoomAt(Math.exp(clamp(dy, -80, 80) * 0.006 * this.speed), g.sx - rect.left, g.sy - rect.top);
    } else if (g.kind === "pan") {
      this.pan(dx, dy);
      const k = 16 / dt;
      this.velocity.panX = dx * k * 0.5;
      this.velocity.panY = dy * k * 0.5;
    } else if (this.mode === "sky") {
      this.lookDrag(dx, dy);
      const k = 16 / dt;
      const perPx = this.pose.fov * DEG / this.camera.height;
      this.velocity.yaw = dx * perPx * k * 0.6;
      this.velocity.pitch = dy * perPx * k * 0.6;
    } else {
      // Same sensitivity as the classic viewer (OrbitControls rotateSpeed 0.7).
      const s = (2 * Math.PI) / Math.max(this.camera.height, 400) * this.rotateSpeed * 0.7;
      this.rotate(-dx * s, -dy * s);
      const k = 16 / dt;
      this.velocity.yaw = -dx * s * k * 0.55;
      this.velocity.pitch = -dy * s * k * 0.55;
    }
  }

  _up(e) {
    if (!this.pointers.has(e.pointerId)) return;
    this.pointers.delete(e.pointerId);
    this.el.releasePointerCapture?.(e.pointerId);
    // A pause before release means the user stopped; do not fling.
    if (performance.now() - this._lastMove > 60) this.stop();
    this._startGesture(null);
    if (this.pointers.size === 0) this.onInteractEnd(e);
  }

  _wheel(e) {
    if (!this.enabled) return;
    e.preventDefault();
    this.onInteractStart(e);
    let dy = e.deltaY;
    if (e.deltaMode === 1) dy *= 16;
    else if (e.deltaMode === 2) dy *= 400;
    // Trackpad pinch arrives as ctrl+wheel with small deltas.
    const intensity = (e.ctrlKey ? 0.012 : 0.0016) * this.speed;
    const factor = Math.exp(clamp(dy, -240, 240) * intensity);
    const rect = this.el.getBoundingClientRect();
    this.zoomAt(factor, e.clientX - rect.left, e.clientY - rect.top);
    this.renderer.markInteraction();
  }

  rotate(dYaw, dPitch) {
    const p = this.pose;
    p.yaw += dYaw;
    p.pitch = clamp(p.pitch + dPitch, -PITCH_LIMIT, PITCH_LIMIT);
    this._changed();
  }

  /** Sky-mode drag: rotate so the sky follows the cursor. */
  lookDrag(dx, dy) {
    const p = this.pose;
    const perPx = (p.fov * DEG) / this.camera.height;
    p.yaw += dx * perPx;
    p.pitch = clamp(p.pitch + dy * perPx, -PITCH_LIMIT, PITCH_LIMIT);
    this._changed();
  }

  pan(dx, dy) {
    // The orbit centre moves within the anchor's frame: an anchored camera
    // keeps its anchor and the offset as the anchor moves through time.
    const p = this.pose;
    const cam = this.camera;
    const scale = cam.pixelScale(Math.max(p.distance, 1));
    const r = cam.right, u = cam.camUp;
    for (let i = 0; i < 3; i++) p.target[i] += (-dx * r[i] + dy * u[i]) * scale;
    this._changed();
  }

  /**
   * Largest vertical field of view. In Sky view Aladin's TAN projection is
   * at most 150° wide, so the WebGL view may not be wider than that either
   * (or the survey and the data would stop registering).
   */
  maxFovFor(mode = this.mode) {
    if (mode !== "sky") return this.maxFov;
    // Aladin spans the sky frame, which padding makes wider than the window.
    const cam = this.camera;
    const aspect = 2 * Math.max(cam.center[0], cam.width - cam.center[0]) / cam.height || 1;
    return Math.min(this.maxFov, (2 * Math.atan(Math.tan(75 * DEG) / aspect)) / DEG);
  }

  /**
   * Zoom by `factor` (<1 zooms in) keeping the point under (x, y) fixed, or,
   * while anchored, keeping the orbit centre in the middle of the view.
   */
  zoomAt(factor, x, y) {
    const p = this.pose;
    if (this.mode === "sky" || p.distance <= 1e-6) {
      const before = p.fov;
      p.fov = clamp(p.fov * factor, this.minFov, this.maxFovFor());
      // Keep the cursor direction steady while zooming.
      const cam = this.camera;
      if (x != null && cam.width > 0) {
        const k = 1 - p.fov / before;
        const perPx = (before * DEG) / cam.height;
        const [cx, cy] = cam.center;
        p.yaw += (x - cx) * perPx * k * -1;
        p.pitch = clamp(p.pitch - (y - cy) * perPx * k, -PITCH_LIMIT, PITCH_LIMIT);
      }
      this._changed();
      return;
    }
    const next = clamp(p.distance * factor, this.minDistance, this.maxDistance);
    const actual = next / p.distance;
    if (x != null && !this.anchored()) {
      // Move the target toward the cursor ray so zoom follows the pointer.
      const cam = this.camera;
      const ray = cam.ray(x, y);
      const f = forwardFromAngles(p.yaw, p.pitch);
      const denom = ray.dir[0] * f[0] + ray.dir[1] * f[1] + ray.dir[2] * f[2];
      if (denom > 1e-4) {
        const t = p.distance / denom;
        const hit = [ray.origin[0] + ray.dir[0] * t, ray.origin[1] + ray.dir[1] * t, ray.origin[2] + ray.dir[2] * t];
        for (let i = 0; i < 3; i++) p.target[i] = hit[i] + (p.target[i] - hit[i]) * actual;
      }
    }
    p.distance = next;
    this._changed();
  }

  _integrate(now) {
    const dtRaw = this._lastIntegrate ? now - this._lastIntegrate : 16;
    this._lastIntegrate = now;
    const dt = clamp(dtRaw, 0, 64);
    const v = this.velocity;
    let moved = false;
    if (this.pointers.size === 0) {
      // Velocities are per 16 ms: scale each step by the frame time so a
      // fling travels as far on a 120 Hz screen as on a 60 Hz one.
      const decay = Math.pow(1 - this.damping, dt / 16);
      const k = dt / 16;
      if (Math.abs(v.yaw) + Math.abs(v.pitch) > 1e-5) {
        this.pose.yaw += v.yaw * k;
        this.pose.pitch = clamp(this.pose.pitch + v.pitch * k, -PITCH_LIMIT, PITCH_LIMIT);
        v.yaw *= decay; v.pitch *= decay;
        moved = true;
      } else {
        v.yaw = v.pitch = 0;
      }
      if (Math.abs(v.panX) + Math.abs(v.panY) > 0.05) {
        this.pan(v.panX * k, v.panY * k);
        v.panX *= decay; v.panY *= decay;
        moved = true;
      } else {
        v.panX = v.panY = 0;
      }
      if (this.autoOrbit && this.mode !== "sky") {
        this.pose.yaw += this.autoOrbit * dt / 1000;
        moved = true;
      }
    }
    if (moved) {
      this.renderer.markInteraction();
      this._changed();
    }
    if (this.autoOrbit && this.mode !== "sky") this.renderer.hold("auto-orbit");
    else this.renderer.continuous.delete("auto-orbit");
  }

  _changed() {
    this.renderer.invalidate();
    this.onChange();
  }
}

/**
 * Held-key camera motion with the classic viewer's directions and speeds,
 * applied to `pose` for `dt` seconds. `keys` holds lower-case letters.
 *
 * 3D: A/D orbit, W/S tilt toward / away from overhead, Shift+W/A/S/D fly the
 * target along the view, Q/E zoom out / in, R/F move along Galactic z.
 * Sky: W/A/S/D turn the gaze (slower when zoomed in), Q/E widen / narrow the
 * field of view. Shift is 4× faster (3× for turning in Sky view).
 */
export function keyMotion(pose, keys, { dt: dt0, fast = false, sky = false, maxSpan = 1, minDistance = 1, maxDistance = 2e5, minFov = MIN_FOV, maxFov = 130, speed = 1 } = {}) {
  // The classic scroll-speed setting scales the keys too.
  const dt = dt0 * (Number.isFinite(speed) && speed > 0 ? speed : 1);
  if (sky) {
    const turn = Math.min(1, pose.fov / 60) * (fast ? 3 : 1);
    if (keys.has("a")) pose.yaw += 1.4 * dt * turn;
    if (keys.has("d")) pose.yaw -= 1.4 * dt * turn;
    if (keys.has("w")) pose.pitch = Math.max(-PITCH_LIMIT, pose.pitch - 1.15 * dt * turn);
    if (keys.has("s")) pose.pitch = Math.min(PITCH_LIMIT, pose.pitch + 1.15 * dt * turn);
    if (keys.has("q")) pose.fov = Math.min(maxFov, pose.fov * Math.exp(1.8 * dt));
    if (keys.has("e")) pose.fov = Math.max(minFov, pose.fov * Math.exp(-1.8 * dt));
    return pose;
  }
  const travel = clamp(Math.max(pose.distance, 1) * 0.01, 1, Math.max(maxSpan * 0.03, 1)) * (fast ? 4 : 1);
  if (fast) {
    const f = forwardFromAngles(pose.yaw, pose.pitch);
    const rl = Math.hypot(f[0], f[1]) || 1;
    const r = [f[1] / rl, -f[0] / rl, 0]; // forward × Galactic up
    const d = travel * dt * 6;
    const fly = (vec, sgn) => { for (let i = 0; i < 3; i++) pose.target[i] += vec[i] * sgn * d; };
    if (keys.has("w")) fly(f, 1);
    if (keys.has("s")) fly(f, -1);
    if (keys.has("a")) fly(r, -1);
    if (keys.has("d")) fly(r, 1);
  } else {
    if (keys.has("a")) pose.yaw += 1.4 * dt;
    if (keys.has("d")) pose.yaw -= 1.4 * dt;
    if (keys.has("w")) pose.pitch = Math.max(-PITCH_LIMIT, pose.pitch - 1.15 * dt);
    if (keys.has("s")) pose.pitch = Math.min(PITCH_LIMIT, pose.pitch + 1.15 * dt);
  }
  if (keys.has("q")) pose.distance = Math.min(maxDistance, pose.distance * Math.exp(1.8 * dt));
  if (keys.has("e")) pose.distance = Math.max(minDistance, pose.distance * Math.exp(-1.8 * dt));
  if (keys.has("r")) pose.target[2] += travel * dt * 5;
  if (keys.has("f")) pose.target[2] -= travel * dt * 5;
  return pose;
}
