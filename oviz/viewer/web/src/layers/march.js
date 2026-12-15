// How many pixels a volume march covers.
//
// Volume data are smooth, so marching them at every pixel of a large or
// high-density screen buys nothing visible, and the cost grows with the
// pixel count. At rest a march covers at most MARCH_REST_PIXELS; while the
// view moves, at most MARCH_MOVE_PIXELS, and fewer again while frames run
// late. The steps along each ray, and so the optics, are untouched: only
// the number of rays changes, and the result is scaled up to the canvas.

// A 1440 × 810 window on a 2× screen (4.7 M pixels) still gets every pixel.
export const MARCH_REST_PIXELS = 4.8e6;
// About the quarter of that window the viewer always used in motion.
export const MARCH_MOVE_PIXELS = 1.1e6;

/**
 * The fraction of the canvas resolution, per axis, that a march runs at.
 * `pixels` is the canvas area in device pixels, `quality` the layer's own
 * ceiling (1 = none) and `ease` the pace factor of a `MarchPace`.
 */
export function marchScale({ pixels, interacting = false, quality = 1, ease = 1 }) {
  const area = Math.max(1, Number(pixels) || 1);
  const rest = Math.min(quality, Math.sqrt(MARCH_REST_PIXELS / area));
  if (!interacting) return rest;
  return Math.min(rest, 0.5, Math.sqrt(MARCH_MOVE_PIXELS / area)) * ease;
}

const LATE_MS = 24; // a frame slower than about 42 a second
const ON_TIME_MS = 19; // a frame at about 60 a second, or faster
const LATE_FRAMES = 4;
const ON_TIME_FRAMES = 150;
const MIN_EASE = 0.5;

/**
 * Follows the frame rate while the view moves. `ease` falls (to MIN_EASE)
 * when frames arrive late, and climbs back to 1 once a long run of them
 * has been on time.
 */
export class MarchPace {
  constructor() {
    this.ease = 1;
    this._late = 0;
    this._onTime = 0;
    this._last = 0;
  }

  /** Call once per rendered frame (`now` in ms); returns the pace factor. */
  frame(now, interacting) {
    if (!interacting) {
      this._last = 0;
      return this.ease;
    }
    const dt = this._last ? now - this._last : 0;
    this._last = now;
    // A gap of a quarter second is a pause, not a slow frame.
    if (!(dt > 0 && dt < 250)) return this.ease;
    if (dt > LATE_MS) {
      this._late += 1;
      this._onTime = 0;
    } else if (dt < ON_TIME_MS) {
      this._onTime += 1;
      this._late = Math.max(0, this._late - 1);
    }
    if (this._late >= LATE_FRAMES && this.ease > MIN_EASE) {
      this.ease = Math.max(MIN_EASE, this.ease * 0.82);
      this._late = 0;
    } else if (this._onTime >= ON_TIME_FRAMES && this.ease < 1) {
      this.ease = Math.min(1, this.ease * 1.1);
      this._onTime = 0;
    }
    return this.ease;
  }
}
