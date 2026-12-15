/* Canvas animations for slides 4, 5 and 6. Self-contained, no libraries.
   Each animation runs only while its slide is active and restarts when the slide is shown. */
(function () {
  'use strict';
  var TAU = Math.PI * 2;

  /* ---------- helpers ---------- */
  function clamp(v, a, b) { return Math.max(a, Math.min(b, v)); }
  function smooth(a, b, t) { var x = clamp((t - a) / (b - a), 0, 1); return x * x * (3 - 2 * x); }
  function lerp(a, b, k) { return a + (b - a) * k; }
  function hex2rgb(h) { h = h.replace('#', ''); return [parseInt(h.substr(0, 2), 16), parseInt(h.substr(2, 2), 16), parseInt(h.substr(4, 2), 16)]; }
  function rgb2hex(r) { return '#' + r.map(function (v) { v = Math.round(clamp(v, 0, 255)); return (v < 16 ? '0' : '') + v.toString(16); }).join(''); }
  function shade(hex, f) { // f>0 toward white, f<0 toward black
    var c = hex2rgb(hex), t = f > 0 ? 255 : 0, a = Math.abs(f);
    return rgb2hex(c.map(function (v) { return v + (t - v) * a; }));
  }
  function mix(h1, h2, k) { var a = hex2rgb(h1), b = hex2rgb(h2); return rgb2hex([lerp(a[0], b[0], k), lerp(a[1], b[1], k), lerp(a[2], b[2], k)]); }
  function hash(n) { var x = Math.sin(n * 127.1 + 311.7) * 43758.5453; return x - Math.floor(x); }

  function sphere(c, x, y, r, col, alpha) {
    if (r <= 0) return;
    var g = c.createRadialGradient(x - r * 0.35, y - r * 0.4, r * 0.08, x, y, r);
    g.addColorStop(0, shade(col, 0.6)); g.addColorStop(0.5, col); g.addColorStop(1, shade(col, -0.4));
    var pa = c.globalAlpha; if (alpha !== undefined) c.globalAlpha = pa * alpha;
    c.fillStyle = g; c.beginPath(); c.arc(x, y, r, 0, TAU); c.fill();
    c.globalAlpha = pa;
  }
  function shadowEllipse(c, x, y, rx, ry, a) {
    c.fillStyle = 'rgba(0,30,60,' + a + ')'; c.beginPath(); c.ellipse(x, y, rx, ry, 0, 0, TAU); c.fill();
  }
  function rrect(c, x, y, w, h, r) {
    c.beginPath(); c.moveTo(x + r, y); c.arcTo(x + w, y, x + w, y + h, r); c.arcTo(x + w, y + h, x, y + h, r);
    c.arcTo(x, y + h, x, y, r); c.arcTo(x, y, x + w, y, r); c.closePath();
  }
  function text(c, s, x, y, size, col, align, weight) {
    c.font = (weight || '700') + ' ' + size + 'px Arial, Helvetica, sans-serif';
    c.fillStyle = col; c.textAlign = align || 'center'; c.textBaseline = 'middle'; c.fillText(s, x, y);
  }

  /* ---------- runner ---------- */
  var A = [];
  function stageScale() {
    var st = document.getElementById('stage'); if (!st) return 1;
    return st.getBoundingClientRect().width / 1920 || 1;
  }
  function setup(cv, w, h) {
    var k = clamp((window.devicePixelRatio || 1) * stageScale(), 1, 3);
    cv.style.width = w + 'px'; cv.style.height = h + 'px';
    cv.width = Math.round(w * k); cv.height = Math.round(h * k);
    var c = cv.getContext('2d'); c.setTransform(k, 0, 0, k, 0, 0); return c;
  }
  function add(slideId, canvasId, w, h, draw) {
    var cv = document.getElementById(canvasId); if (!cv) return;
    A.push({ sl: document.getElementById(slideId), cv: cv, w: w, h: h, draw: draw, c: setup(cv, w, h), on: false, t0: 0 });
  }
  var FIXM = /[?&]t=([0-9.]+)/.exec(location.search), FIX = FIXM ? parseFloat(FIXM[1]) : null; // ?t=SECONDS freezes the animation (for review)
  var lastScale = 0;
  function loop(ts) {
    var sc = stageScale();
    if (Math.abs(sc - lastScale) > 0.01) { lastScale = sc; A.forEach(function (a) { a.c = setup(a.cv, a.w, a.h); }); }
    A.forEach(function (a) {
      var act = a.sl.classList.contains('active');
      if (act && !a.on) { a.on = true; a.t0 = ts; }
      if (!act) { a.on = false; return; }
      a.c.clearRect(0, 0, a.w, a.h);
      a.draw(a.c, FIX !== null ? FIX : (ts - a.t0) / 1000);
    });
    requestAnimationFrame(loop);
  }

  /* =====================================================================
     SLIDE 4: the core of the problem. A peptide meets the groove of one
     HLA allele and the model answers: presented or not?
     ===================================================================== */
  var NAVY = '#003366', BLUE = '#0055A4', AMBER = '#D97706', GREY = '#7B8794', RED = '#B3202C', GREEN = '#2C7A4B';

  var CORE = [
    { al: 'A', seq: 'GILGFVFTL', fit: true, p: 0.94 },
    { al: 'C', seq: 'GILGFVFTL', fit: false, p: 0.04 },
    { al: 'A', seq: 'SEKPDHGWY', fit: false, p: 0.03 },
    { al: 'A', seq: 'NLVPMVATV', fit: true, p: 0.91 }
  ];
  var CAL = {
    A: { name: 'HLA-A*02:01', cap: 'anchors P2 + P9', col: '#0055A4', helix: '#9DB0DC', aidx: 1, lab: 'pocket B', base: '#D97706' },
    C: { name: 'HLA-C*05:01', cap: 'anchors P3 + P9', col: '#0E7490', helix: '#9FCFE0', aidx: 2, lab: 'pocket C', base: '#0E7490' }
  };
  var CPER = 5.2;

  function core3d(c, o) {
    var items = [], i, j, side, xs = [];
    function R(p) { return rot(p, o.ay, o.ax); }
    function P(p) { return prj(R(p), o.cx, o.cy, o.f); }
    for (i = 0; i < 9; i++) xs.push((i - 4) * 72);
    // floor
    var fl = [[-380, 70, -150], [380, 70, -150], [380, 70, 150], [-380, 70, 150]].map(P);
    c.fillStyle = o.floorCol; c.strokeStyle = '#C4D0E4'; c.lineWidth = 2;
    c.beginPath(); fl.forEach(function (q, n) { n ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); c.closePath(); c.fill(); c.stroke();
    c.strokeStyle = 'rgba(150,170,205,0.5)'; c.lineWidth = 1.2;
    for (i = -300; i <= 300; i += 100) { var a1 = P([i, 70, -150]), a2 = P([i, 70, 150]); c.beginPath(); c.moveTo(a1[0], a1[1]); c.lineTo(a2[0], a2[1]); c.stroke(); }
    for (j = -100; j <= 100; j += 100) { var b1 = P([-380, 70, j]), b2 = P([380, 70, j]); c.beginPath(); c.moveTo(b1[0], b1[1]); c.lineTo(b2[0], b2[1]); c.stroke(); }
    // pockets B and F
    [[o.aidx, o.ringB], [8, o.ringF]].forEach(function (pk) {
      var pts = [], n;
      for (n = 0; n <= 36; n++) { var a = n / 36 * TAU; pts.push(P([xs[pk[0]] + Math.cos(a) * pk[1].r, 70, Math.sin(a) * pk[1].r])); }
      c.beginPath(); pts.forEach(function (q, m) { m ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); c.closePath();
      c.fillStyle = shade(pk[1].col, -0.2) + 'AA'; c.fill(); c.strokeStyle = pk[1].col; c.lineWidth = 4 + pk[1].w; c.stroke();
    });
    // two helices
    for (side = -1; side <= 1; side += 2) {
      for (j = 0; j < 64; j++) {
        var u = j / 63, ang = j * 0.62 + (side > 0 ? 1.1 : 0);
        var p = [-350 + u * 700, 4 + Math.sin(ang) * 30, side * 125 + Math.cos(ang) * 30], r = R(p);
        items.push({ z: r[2], d: (function (rr) { return function () { var q = prj(rr, o.cx, o.cy, o.f); sphere(c, q[0], q[1], 12 * q[2], o.helix, 0.96); }; })(r) });
      }
    }
    // the peptide
    var beads = [];
    for (i = 0; i < 9; i++) beads.push([xs[i] + o.off[0], o.off[1] + ((i === o.aidx || i === 8) ? o.sink : 0), o.off[2]]);
    for (i = 0; i < 8; i++) {
      (function (a, b) {
        var ra = R(a), rb = R(b);
        items.push({ z: (ra[2] + rb[2]) / 2 - 1, d: function () {
          var qa = prj(ra, o.cx, o.cy, o.f), qb = prj(rb, o.cx, o.cy, o.f), pa = c.globalAlpha;
          c.globalAlpha = pa * o.alpha; c.strokeStyle = '#8FA9C9'; c.lineWidth = 8 * (qa[2] + qb[2]) / 2; c.lineCap = 'round';
          c.beginPath(); c.moveTo(qa[0], qa[1]); c.lineTo(qb[0], qb[1]); c.stroke(); c.globalAlpha = pa;
        } });
      })(beads[i], beads[i + 1]);
    }
    for (i = 0; i < 9; i++) {
      (function (idx) {
        var rb = R(beads[idx]), anchor = (idx === o.aidx || idx === 8);
        var col = anchor ? (idx === o.aidx ? o.anchorColB : o.anchorColF) : '#5B8FC9';
        items.push({ z: rb[2], d: function () {
          var q = prj(rb, o.cx, o.cy, o.f), rad = (anchor ? 28 : 24) * q[2], pa = c.globalAlpha;
          c.globalAlpha = pa * o.alpha;
          if (o.off[1] < 20) { var f2 = P([beads[idx][0], 70, o.off[2]]); c.fillStyle = 'rgba(0,30,60,0.16)'; c.beginPath(); c.ellipse(f2[0], f2[1], rad * 0.9, rad * 0.35, 0, 0, TAU); c.fill(); }
          sphere(c, q[0], q[1], rad, col, 1);
          text(c, o.seq.charAt(idx), q[0], q[1] + 1, Math.round(rad * 0.95), '#FFFFFF', 'center');
          if (anchor) text(c, 'P' + (idx + 1), q[0], q[1] - rad - 14 * q[2], Math.round(18 * q[2] + 4), col, 'center');
          c.globalAlpha = pa;
        } });
      })(i);
    }
    items.sort(function (a, b) { return b.z - a.z; });
    items.forEach(function (it) { it.d(); });
    var lb = P([xs[o.aidx], 70, -176]), lf = P([xs[8], 70, -176]), LX = o.limX;
    function halo(sx, sy, lab, hc) { c.font = '700 26px Arial, Helvetica, sans-serif'; c.textAlign = 'center'; c.textBaseline = 'middle'; c.lineJoin = 'round'; c.lineWidth = 7; c.strokeStyle = '#FFFFFF'; c.strokeText(lab, sx, sy); c.fillStyle = hc; c.fillText(lab, sx, sy); }
    halo(clamp(lb[0], o.cx - LX, o.cx + LX), Math.min(lb[1] + 22, o.maxY), o.lab, o.ringB.base);
    halo(clamp(lf[0], o.cx - LX, o.cx + LX), Math.min(lf[1] + 22, o.maxY), 'pocket F', AMBER);
  }

  function drawCore(c, t) {
    var n = CORE.length, tc = t % (CPER * n), k = Math.floor(tc / CPER), tt = tc - k * CPER, it = CORE[k], fit = it.fit, al = CAL[it.al], i;
    var sceneA = smooth(0, 0.35, tt) * (1 - smooth(CPER - 0.35, CPER, tt));
    // ---- allele pill and its anchor positions
    c.globalAlpha = sceneA;
    c.fillStyle = al.col; rrect(c, 430, 8, 300, 54, 14); c.fill();
    text(c, al.name, 580, 36, 30, '#FFFFFF', 'center');
    text(c, al.cap, 580, 88, 26, al.col, 'center');
    // ---- motion of the peptide and colours of the groove
    var e1 = smooth(0, 1.5, tt), offx = lerp(-640, 0, e1), offy = lerp(-250, -170, e1), offz = lerp(-170, 0, e1), sink = 0, alpha = smooth(0, 0.5, tt);
    var floorCol = '#E3EAF7', fl = 0, g = 0;
    if (fit) {
      offy = lerp(-170, 0, smooth(1.5, 2.5, tt)); sink = 40 * smooth(2.4, 3.2, tt);
      var lv = smooth(3.8, 4.8, tt); offy -= 260 * lv; offx += 380 * lv; alpha *= 1 - lv;
      g = smooth(2.4, 3.0, tt) * (1 - smooth(3.9, 4.6, tt));
      floorCol = mix('#E3EAF7', '#BFE3CB', 0.85 * g);
    } else {
      offy = lerp(-170, -62, smooth(1.5, 2.2, tt));
      var rj = smooth(2.6, 3.7, tt); offy = lerp(offy, -270, rj); offx += -560 * rj; alpha *= 1 - smooth(3.0, 3.9, tt);
      fl = smooth(2.0, 2.3, tt) * (1 - smooth(2.9, 3.5, tt));
      floorCol = mix('#E3EAF7', '#F6C9C9', 0.9 * fl);
    }
    function state(base) {
      if (fit) return tt > 2.4 ? mix(base, GREEN, smooth(2.4, 2.9, tt)) : base;
      return mix(base, RED, fl);
    }
    var ringW = fit ? 3 * g * (0.5 + 0.5 * Math.sin(tt * 9)) : 3 * fl;
    c.save(); c.translate(580, 322); c.scale(1.12, 1.12);
    core3d(c, { ay: 0.32 * Math.sin(t * 0.4), ax: 0.8, cx: 0, cy: 0, f: 1250, off: [offx, offy, offz], sink: sink, alpha: alpha, seq: it.seq, helix: al.helix,
      floorCol: floorCol, aidx: al.aidx, lab: al.lab,
      ringB: { r: 30, col: state(al.base), w: ringW, base: al.base }, ringF: { r: 30, col: state(AMBER), w: ringW },
      anchorColB: state(al.base), anchorColF: state(AMBER), limX: 330, maxY: 175 });
    c.restore();
    c.globalAlpha = 1;
    // ---- model output panel: one row per (peptide, allele) pair
    var x0 = 1190, w = 506;
    text(c, 'Model output', x0, 24, 24, '#7B8794', 'left', '400');
    text(c, 'P(presented)', x0, 58, 36, NAVY, 'left');
    for (i = 0; i < n; i++) {
      if (i > k) break;
      var y = 96 + i * 100, active = (i === k), tti = active ? tt : 99, row = CORE[i], vt2 = row.fit ? 2.8 : 2.4;
      c.globalAlpha = active ? smooth(0.2, 0.7, tt) : 1;
      c.fillStyle = '#FFFFFF'; c.strokeStyle = active && tti < vt2 ? '#9AA5B1' : (row.fit ? GREEN : RED); c.lineWidth = 3;
      if (active && tti < vt2) c.setLineDash([8, 6]);
      rrect(c, x0, y, w, 92, 14); c.fill(); c.stroke(); c.setLineDash([]);
      text(c, CAL[row.al].name, x0 + 22, y + 17, 21, CAL[row.al].col, 'left');
      var q; for (q = 0; q < 9; q++) text(c, row.seq.charAt(q), x0 + 36 + q * 31, y + 50, 30, NAVY, 'center');
      var frac = tti < vt2 ? 0 : smooth(vt2, vt2 + 0.8, tti), val = row.p * frac;
      c.fillStyle = '#EEF2F6'; rrect(c, x0 + 22, y + 72, 330, 12, 6); c.fill();
      if (val > 0.002) { c.fillStyle = row.fit ? GREEN : RED; rrect(c, x0 + 22, y + 72, Math.max(10, 330 * val), 12, 6); c.fill(); }
      if (tti < vt2) text(c, '?', x0 + w - 40, y + 46, 44, '#9AA5B1', 'center');
      else { text(c, val.toFixed(2), x0 + w - 18, y + 30, 36, row.fit ? GREEN : RED, 'right'); text(c, row.fit ? 'presented' : 'not presented', x0 + w - 18, y + 68, 21, row.fit ? GREEN : RED, 'right', '400'); }
      c.globalAlpha = 1;
    }
    text(c, 'illustrative probabilities', 1696, 532, 20, '#9AA5B1', 'right', '400');
  }

  /* =====================================================================
     SLIDE 5: true 3D groove with an orbiting camera
     ===================================================================== */
  function rot(p, ay, ax) {
    var x = p[0] * Math.cos(ay) + p[2] * Math.sin(ay), z = -p[0] * Math.sin(ay) + p[2] * Math.cos(ay), y = p[1];
    return [x, y * Math.cos(ax) - z * Math.sin(ax), y * Math.sin(ax) + z * Math.cos(ax)];
  }
  function prj(p, cx, cy, f) { var k = f / (f + p[2]); return [cx + p[0] * k, cy + p[1] * k, k]; }
  var SEQ = 'GILGFVFTL'.split('');

  /* opts: {t, ay, ax, cx, cy, f, helix, pocketB:{r,col}, pocketF:{r,col}, anchorLetters:[b,f], anchorCols:[b,f], dropPhase} */
  function groove3d(c, o) {
    var items = [], i, j, side, A1 = o.anchorIdx || 1;
    function P(p) { return prj(rot(p, o.ay, o.ax), o.cx, o.cy, o.f); }
    function R(p) { return rot(p, o.ay, o.ax); }
    // floor
    var fl = [[-380, 70, -150], [380, 70, -150], [380, 70, 150], [-380, 70, 150]].map(P);
    c.fillStyle = '#E3EAF7'; c.strokeStyle = '#C4D0E4'; c.lineWidth = 2;
    c.beginPath(); fl.forEach(function (q, n) { n ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); c.closePath(); c.fill(); c.stroke();
    c.strokeStyle = 'rgba(150,170,205,0.5)'; c.lineWidth = 1.2;
    for (i = -300; i <= 300; i += 100) { var a1 = P([i, 70, -150]), a2 = P([i, 70, 150]); c.beginPath(); c.moveTo(a1[0], a1[1]); c.lineTo(a2[0], a2[1]); c.stroke(); }
    for (j = -100; j <= 100; j += 100) { var b1 = P([-380, 70, j]), b2 = P([380, 70, j]); c.beginPath(); c.moveTo(b1[0], b1[1]); c.lineTo(b2[0], b2[1]); c.stroke(); }
    // pockets (rings on the floor)
    var xs = []; for (i = 0; i < 9; i++) xs.push((i - 4) * 72);
    [[A1, o.pocketB], [8, o.pocketF]].forEach(function (pk) {
      var pts = [], n; for (n = 0; n <= 36; n++) { var a = n / 36 * TAU; pts.push(P([xs[pk[0]] + Math.cos(a) * pk[1].r, 70, Math.sin(a) * pk[1].r])); }
      c.beginPath(); pts.forEach(function (q, m) { m ? c.lineTo(q[0], q[1]) : c.moveTo(q[0], q[1]); }); c.closePath();
      c.fillStyle = shade(pk[1].col, -0.2) + 'AA'; c.fill();
      c.strokeStyle = pk[1].col; c.lineWidth = 4; c.stroke();
    });
    // helices as chains of spheres
    var N = 64, hc = o.helix;
    for (side = -1; side <= 1; side += 2) {
      for (j = 0; j < N; j++) {
        var u = j / (N - 1), ang = j * 0.62 + (side > 0 ? 1.1 : 0);
        var p = [-350 + u * 700, 4 + Math.sin(ang) * 30, side * 125 + Math.cos(ang) * 30];
        var r = R(p); items.push({ z: r[2], d: (function (pp, rr) { return function () { var q = prj(rr, o.cx, o.cy, o.f); sphere(c, q[0], q[1], 12 * q[2], hc, 0.96); }; })(p, r) });
      }
    }
    // peptide
    var t = o.t, beads = [];
    for (i = 0; i < 9; i++) {
      var land = smooth(0.4 + i * 0.16, 1.5 + i * 0.16, t), y = -150 * (1 - land);
      var anchor = (i === A1 || i === 8), sink = anchor ? smooth(3.0, 4.2, t) * 40 : 0;
      beads.push([xs[i], y + sink, 0]);
    }
    for (i = 0; i < 8; i++) { // backbone
      (function (a, b) { var ra = R(a), rb = R(b); items.push({ z: (ra[2] + rb[2]) / 2 - 1, d: function () { var qa = prj(ra, o.cx, o.cy, o.f), qb = prj(rb, o.cx, o.cy, o.f); c.strokeStyle = '#8FA9C9'; c.lineWidth = 8 * (qa[2] + qb[2]) / 2; c.lineCap = 'round'; c.beginPath(); c.moveTo(qa[0], qa[1]); c.lineTo(qb[0], qb[1]); c.stroke(); } }); })(beads[i], beads[i + 1]);
    }
    for (i = 0; i < 9; i++) {
      (function (idx) {
        var rb = R(beads[idx]), anchor = (idx === A1 || idx === 8);
        var col = anchor ? (idx === A1 ? o.anchorCols[0] : o.anchorCols[1]) : '#5B8FC9';
        var letter = anchor ? (idx === A1 ? o.anchorLetters[0] : o.anchorLetters[1]) : SEQ[idx];
        items.push({ z: rb[2], d: function () {
          var q = prj(rb, o.cx, o.cy, o.f), rad = (anchor ? 28 : 24) * q[2];
          var fl2 = P([beads[idx][0], 70, 0]); c.fillStyle = 'rgba(0,30,60,0.16)'; c.beginPath(); c.ellipse(fl2[0], fl2[1], rad * 0.9, rad * 0.35, 0, 0, TAU); c.fill();
          sphere(c, q[0], q[1], rad, col, 1);
          text(c, letter, q[0], q[1] + 1, Math.round(rad * 0.95), '#FFFFFF', 'center');
          text(c, 'P' + (idx + 1), q[0], q[1] - rad - 14 * q[2], Math.round(18 * q[2] + 4), anchor ? AMBER : '#7B8794', 'center');
        } });
      })(i);
    }
    items.sort(function (a, b) { return b.z - a.z; });
    items.forEach(function (it) { it.d(); });
    // pocket labels
    var lb = P([xs[A1], 70, -176]), lf = P([xs[8], 70, -176]);
    var LX = o.limX || 1e9;
    text(c, o.labelB || 'pocket B', clamp(lb[0], -LX, LX), Math.min(lb[1] + 22, o.maxY || 1e9), 26, o.pocketB.col, 'center');
    text(c, o.labelF || 'pocket F', clamp(lf[0], -LX, LX), Math.min(lf[1] + 22, o.maxY || 1e9), 26, o.pocketF.col, 'center');
  }

  function drawAnchors(c, t) {
    var k = t % 9, tt = k;
    var fade = smooth(0, 0.4, k) * (1 - smooth(8.4, 9, k));
    c.globalAlpha = fade;
    c.save(); c.translate(410, 300); c.scale(1.08, 1.08);
    groove3d(c, { t: tt, ay: 0.32 * Math.sin(t * 0.42), ax: 0.8, cx: 0, cy: 0, f: 1250, helix: '#9DB0DC', maxY: 250, limX: 318,
      pocketB: { r: 30, col: AMBER }, pocketF: { r: 30, col: AMBER }, anchorLetters: ['L', 'V'], anchorCols: [AMBER, AMBER] });
    c.restore();
    c.globalAlpha = 1;
  }

  var ALLELES = [
    { name: 'HLA-A*02:01', cap: 'anchors P2 + P9', idx: 1, lab: 'pocket B', col: '#0055A4', helix: '#9DB0DC', B: { r: 30, col: '#D97706' }, F: { r: 28, col: '#D97706' }, L: ['L', 'V'], C: ['#D97706', '#D97706'] },
    { name: 'HLA-B*07:02', cap: 'anchors P2 + P9', idx: 1, lab: 'pocket B', col: '#2C7A4B', helix: '#9CC9AE', B: { r: 17, col: '#7B8794' }, F: { r: 32, col: '#D97706' }, L: ['P', 'L'], C: ['#7B8794', '#D97706'] },
    { name: 'HLA-B*27:05', cap: 'anchors P2 + P9', idx: 1, lab: 'pocket B', col: '#7B2D8E', helix: '#C4A3D4', B: { r: 30, col: '#B3202C' }, F: { r: 32, col: '#D97706' }, L: ['R', 'L'], C: ['#2563EB', '#D97706'] },
    { name: 'HLA-C*05:01', cap: 'anchors P3 + P9', idx: 2, lab: 'pocket C', col: '#0E7490', helix: '#9FCFE0', B: { r: 30, col: '#0E7490' }, F: { r: 30, col: '#D97706' }, L: ['L', 'L'], C: ['#0E7490', '#D97706'] }
  ];
  function drawPoly(c, t) {
    var per = 6, idx = Math.floor(t / per) % ALLELES.length, k = t % per, al = ALLELES[idx];
    var fade = smooth(0, 0.5, k) * (1 - smooth(per - 0.5, per, k));
    c.globalAlpha = 1;
    var pw = 300; c.fillStyle = al.col; rrect(c, 410 - pw / 2, 14, pw, 56, 14); c.fill();
    text(c, al.name, 410, 43, 30, '#FFFFFF', 'center');
    c.globalAlpha = fade;
    text(c, al.cap, 410, 100, 26, al.col, 'center');
    c.save(); c.translate(410, 335); c.scale(1.08, 1.08);
    groove3d(c, { t: 4.6, ay: 0.32 * Math.sin(t * 0.42 + 1.6), ax: 0.8, cx: 0, cy: 0, f: 1250, helix: al.helix, maxY: 235, limX: 318,
      anchorIdx: al.idx, labelB: al.lab, pocketB: al.B, pocketF: al.F, anchorLetters: al.L, anchorCols: al.C });
    c.restore();
    c.globalAlpha = 1;
  }

  /* =====================================================================
     SLIDE 6: a filter funnel and three applications
     ===================================================================== */
  var PAL = ['#5B8FC9', '#2C7A4B', '#7B2D8E', '#D4537E', '#4F7C8F', '#8E6BBF'];
  var GATES = [{ x: 470, label: 'Binds the HLA groove', p: 0.42 }, { x: 860, label: 'Survives the proteasome', p: 0.5 }, { x: 1250, label: 'Carried by TAP', p: 0.6 }];
  function drawFilters(c, t) {
    var W = 1696, mid = 176, tubeH = 150;
    // tube
    var tg = c.createLinearGradient(0, mid - tubeH / 2, 0, mid + tubeH / 2);
    tg.addColorStop(0, '#F5F9FD'); tg.addColorStop(0.5, '#E6EEF8'); tg.addColorStop(1, '#D3DFEF');
    c.fillStyle = tg; c.strokeStyle = '#B9C6D3'; c.lineWidth = 3; rrect(c, 20, mid - tubeH / 2, 1500, tubeH, 70); c.fill(); c.stroke();
    // end box
    c.fillStyle = '#E8F3EA'; c.strokeStyle = '#2C7A4B'; c.lineWidth = 5; rrect(c, 1530, mid - 100, 150, 200, 26); c.fill(); c.stroke();
    text(c, 'Cell', 1605, mid - 28, 26, '#2C7A4B', 'center'); text(c, 'surface', 1605, mid + 4, 26, '#2C7A4B', 'center');
    // particles
    var V = 210, spawnEvery = 0.24, n0 = Math.max(0, Math.floor((t - 8.5) / spawnEvery)), n1 = Math.floor(t / spawnEvery), n, g;
    var gateHit = [0, 0, 0], arrived = 0;
    for (n = n0; n <= n1; n++) {
      var born = n * spawnEvery, age = t - born, x = 40 + V * age;
      var lane = (hash(n) - 0.5) * 2, z = hash(n + 9) * 0.6 + 0.4;
      var y = mid + lane * 44, r = 17 * z + 5, col = PAL[n % PAL.length];
      var fate = 99; for (g = 0; g < 3; g++) { if (hash(n * 3 + g + 5) > GATES[g].p) { fate = g; break; } }
      var failX = fate < 99 ? GATES[fate].x : 1e9;
      if (x < failX) {
        shadowEllipse(c, x, y + r + 6, r, r * 0.35, 0.12 * z);
        sphere(c, x, y, r, col, 1);
      } else if (fate < 99) {
        var fa = (x - failX) / V;
        if (fa < 0.9) { var fy = y + fa * fa * 260, fx = failX + fa * 40; sphere(c, fx, fy, r * (1 - fa * 0.3), mix(col, '#9AA5B1', 0.8), 1 - fa / 0.9); }
        if (fa < 0.35) { gateHit[fate] = Math.max(gateHit[fate], 1 - fa / 0.35); }
      } else {
        if (x < 1590) { sphere(c, x, y, r, AMBER, 1); }
        else { var pa = smooth(1590, 1700, x); arrived = Math.max(arrived, 1 - Math.abs(pa - 0.2) * 2); }
      }
    }
    // gates
    for (g = 0; g < 3; g++) {
      var gx = GATES[g].x, gl = gateHit[g];
      c.fillStyle = 'rgba(217,119,6,' + (0.85 + 0.15 * gl) + ')'; rrect(c, gx - 9, mid - tubeH / 2 - 24, 18, tubeH + 48, 7); c.fill();
      if (gl > 0) { c.fillStyle = 'rgba(217,119,6,' + (0.22 * gl) + ')'; c.fillRect(gx - 40, mid - tubeH / 2, 80, tubeH); }
      text(c, GATES[g].label, gx, mid + tubeH / 2 + 46, 26, AMBER, 'center');
    }
    text(c, 'All candidate peptides', 44, mid - tubeH / 2 - 26, 24, '#7B8794', 'left', '400');
    text(c, 'illustrative', 1680, 14, 20, '#9AA5B1', 'right', '400');
    // arrival glow
    if (arrived > 0) { c.fillStyle = 'rgba(44,122,75,' + (0.3 * arrived) + ')'; rrect(c, 1530, mid - 100, 150, 200, 26); c.fill(); }
  }

  var APPS = [
    { title: 'Cancer vaccines', cap: 'tumour mutation', col: '#B3202C', cell: '#F3C6CB', pep: '#FF7043' },
    { title: 'Pathogen vaccines', cap: 'viral peptides', col: '#2C7A4B', cell: '#CDE8D6', pep: '#F59E0B' },
    { title: 'Autoimmune disease', cap: 'self-peptides', col: '#7B2D8E', cell: '#E4D0EC', pep: '#F59E0B' }
  ];
  function drawApps(c, t) {
    var pw = 540, gap = 38, i, j;
    for (i = 0; i < 3; i++) {
      var a = APPS[i], x0 = i * (pw + gap), cx = x0 + pw / 2;
      c.fillStyle = '#FFFFFF'; c.strokeStyle = a.col; c.lineWidth = 4; rrect(c, x0 + 2, 2, pw - 4, 376, 22); c.fill(); c.stroke();
      c.save(); rrect(c, x0 + 2, 2, pw - 4, 376, 22); c.clip(); c.fillStyle = a.col; c.fillRect(x0, 0, pw, 60); c.restore();
      text(c, a.title, cx, 31, 30, '#FFFFFF', 'center');
      text(c, a.cap, cx, 84, 24, '#7B8794', 'center', '400');
      var ph = (t * 0.55 + i * 0.7) % 1, near = smooth(0.25, 0.55, ph) * (1 - smooth(0.78, 1, ph));
      var cellY = 184, tY = 328 - near * 54;
      // cell
      var cg = c.createRadialGradient(cx - 26, cellY - 28, 8, cx, cellY, 76);
      cg.addColorStop(0, '#FFFFFF'); cg.addColorStop(0.35, a.cell); cg.addColorStop(1, mix(a.cell, a.col, 0.55));
      shadowEllipse(c, cx, cellY + 84, 60, 8, 0.12);
      c.fillStyle = cg; c.beginPath(); c.arc(cx, cellY, 70, 0, TAU); c.fill();
      c.strokeStyle = a.col; c.lineWidth = 3; c.stroke();
      // motif inside the cell
      if (i === 1) { for (j = 0; j < 5; j++) { var vx = cx - 40 + (j % 3) * 36 + (j > 2 ? 16 : 0), vy = cellY - 4 + Math.floor(j / 3) * 34 + Math.sin(t * 2 + j) * 3; c.strokeStyle = '#2C7A4B'; c.lineWidth = 2; for (var s = 0; s < 8; s++) { var an = s / 8 * TAU; c.beginPath(); c.moveTo(vx + Math.cos(an) * 8, vy + Math.sin(an) * 8); c.lineTo(vx + Math.cos(an) * 13, vy + Math.sin(an) * 13); c.stroke(); } sphere(c, vx, vy, 8, '#2C7A4B', 1); } }
      else if (i === 0) { var sx = cx + 6, sy = cellY + 6; c.fillStyle = a.col; c.beginPath(); for (j = 0; j < 10; j++) { var rr = j % 2 ? 9 : 20, an2 = j / 10 * TAU - Math.PI / 2 + t * 0.6; c.lineTo(sx + Math.cos(an2) * rr, sy + Math.sin(an2) * rr); } c.closePath(); c.fill(); }
      else { c.fillStyle = a.col; c.beginPath(); c.arc(cx, cellY + 4, 18, 0, TAU); c.fill(); c.fillStyle = a.cell; c.beginPath(); c.arc(cx, cellY + 4, 8, 0, TAU); c.fill(); }
      // peptides on the lower surface (facing the T cell)
      for (j = 0; j < 5; j++) {
        var ang = Math.PI / 2 + (j - 2) * 0.36, px = cx + Math.cos(ang) * 78, py = cellY + Math.sin(ang) * 78, pulse = 1 + 0.18 * Math.sin(t * 4 + j) * near;
        c.strokeStyle = a.col; c.lineWidth = 3; c.beginPath(); c.moveTo(cx + Math.cos(ang) * 68, cellY + Math.sin(ang) * 68); c.lineTo(px, py); c.stroke();
        sphere(c, px + Math.cos(ang) * 8, py + Math.sin(ang) * 8, 9 * pulse, (i === 0 && j === 2) ? '#FF7043' : a.pep, 1);
      }
      // T cell
      var tg2 = c.createRadialGradient(cx - 14, tY - 14, 5, cx, tY, 44);
      tg2.addColorStop(0, '#7FB2D6'); tg2.addColorStop(1, '#2A5A7B');
      c.fillStyle = tg2; c.beginPath(); c.arc(cx, tY, 40, 0, TAU); c.fill();
      c.strokeStyle = '#2A5A7B'; c.lineWidth = 4; c.lineCap = 'round';
      for (j = -1; j <= 1; j++) { c.beginPath(); c.moveTo(cx + j * 14, tY - 38); c.lineTo(cx + j * 14, tY - 52); c.stroke(); }
      text(c, 'T', cx, tY + 1, 34, '#FFFFFF', 'center');
      if (near > 0.5) { c.strokeStyle = 'rgba(217,119,6,' + (0.7 * (near - 0.5) * 2) + ')'; c.lineWidth = 5; c.beginPath(); c.arc(cx, cellY + 80, 22 + 10 * Math.sin(t * 6), 0, TAU); c.stroke(); }
    }
  }

  /* ---------- register ---------- */
  function init() {
    add('s04', 'c4', 1696, 540, drawCore);
    add('s05', 'c5a', 820, 620, drawAnchors);
    add('s05', 'c5b', 820, 620, drawPoly);
    add('s06', 'c6a', 1696, 330, drawFilters);
    add('s06', 'c6b', 1696, 380, drawApps);
    requestAnimationFrame(loop);
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', init); else init();
})();
