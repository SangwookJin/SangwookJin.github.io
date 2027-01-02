/* Theme toggle + hash shortcuts (#prologue/#ch01~#ch16/#p2-prologue/#p2-ch01~#p2-ch10/#p3-ch01~#p3-ch07/#sup1-ch01~#sup1-ch05/#meas-ch01-pressure/#meas-ch02-psp/#meas-ch03-thermocouple-rtd/#meas-ch04-ir-thermography/#meas-ch05-heat-flux/#meas-ch06-hot-wire/#meas-ch07-schlieren-bos/#meas-ch08-interferometry/#meas-ch09-piv-ptv/#meas-ch10-ldv-lda/#meas-ch11-plif/#meas-ch13-lita-libs-raman/#sup2-ch00~#sup2-ch11/#p4-prologue/#p4-ch01~#p4-ch10/#p5-prologue/#p5-ch01~#p5-ch08/#p6-prologue/#p6-ch01~#p6-ch06/#p7-prologue/#p7-ch01~#p7-ch05/#sup3-prologue/#sup3-ch01~#sup3-ch07/#p10-prologue/#p10-ch01~#p10-ch08/#p11-prologue/#p11-ch01~#p11-ch06/#p12-prologue/#p12-ch01~#p12-ch06/#p13-prologue/#p13-ch01~#p13-ch06/#p14-prologue/#p14-ch01~#p14-ch07/#p15-prologue/#p15-ch01~#p15-ch07/#p16-prologue/#p16-ch01~#p16-ch07/#p16-ch08/#p16-ch09/#p17-prologue/#p17-ch01~#p17-ch09/#p18-prologue/#p18-ch01~#p18-ch06/#p20-prologue/#p20-ch01~#p20-ch07/#p21-ch01/#p21-ch02/#p21-ch17/#p21-ch03/#p21-ch04/#p21-ch05/#p21-ch06/#p21-ch07/#p21-ch08/#p21-ch09/#p21-ch10/#p21-ch11/#p21-ch12/#p21-ch16/#p21-ch18/#p21-ch19/#p21-ch20/#p21-ch21/#p21-ch22/#p21-ch23/#p21-ch24/#p21-ch25/#p21-ch13/#p22-prologue/#p22-ch01~#p22-ch06/#p23-prologue/#p23-ch01~#p23-ch06/#p24-prologue/#p24-ch01~#p24-ch06/#p25-prologue/#p25-ch01~#p25-ch05/#p26-prologue/#p26-ch01~#p26-ch06/#p27-prologue/#p27-ch01~#p27-ch06/#p28-prologue/#p28-ch01~#p28-ch08/#appendix/#appendix2 → 장 페이지) */
(function () {
  var root = document.documentElement;

  function effectiveTheme() {
    var stored = null;
    try { stored = localStorage.getItem("theme"); } catch (e) {}
    if (stored === "dark" || stored === "light") return stored;
    return window.matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  }

  function setLabel(theme) {
    var btn = document.querySelector(".theme-toggle");
    if (btn) btn.setAttribute("aria-label", theme === "dark" ? "밝은 화면으로 전환" : "어두운 화면으로 전환");
  }

  function apply(theme) {
    if (theme === "dark" || theme === "light") {
      root.setAttribute("data-theme", theme);
    } else {
      root.removeAttribute("data-theme");
    }
    setLabel(effectiveTheme());
  }

  var stored = null;
  try { stored = localStorage.getItem("theme"); } catch (e) {}
  apply(stored);

  window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", function () {
    setLabel(effectiveTheme());
  });

  document.addEventListener("click", function (ev) {
    var btn = ev.target.closest ? ev.target.closest(".theme-toggle") : null;
    if (!btn) return;
    ev.preventDefault();
    var next = effectiveTheme() === "dark" ? "light" : "dark";
    apply(next);
    try { localStorage.setItem("theme", next); } catch (e) {}
    setLabel(next);
  });

  /* Short share links on the home page: /#prologue, /#ch01 ~ /#ch14, /#p7-prologue ~ /#p7-ch05, /#p2-prologue, /#p2-ch01 ~ /#p2-ch10, /#p3-ch01 ~ /#p3-ch07, /#sup1-ch01 ~ /#sup1-ch05, /#sup2-ch01 ~ /#sup2-ch09, /#appendix, /#appendix2 */
  var MAP = { prologue: "prologue.html", "p2-prologue": "p2-prologue.html", appendix: "appendix.html", appendix2: "appendix2.html", ch01: "ch01.html", ch02: "ch02.html", ch03: "ch03.html", ch04: "ch04.html", ch05: "ch05.html", ch06: "ch06.html", ch07: "ch07.html", ch08: "ch08.html", ch09: "ch09.html", ch10: "ch10.html", ch11: "ch11.html", ch12: "ch12.html", ch13: "ch13.html", ch14: "ch14.html", ch15: "ch15.html", ch16: "ch16.html", "p2-ch01": "p2-ch01.html", "p2-ch02": "p2-ch02.html", "p2-ch03": "p2-ch03.html", "p2-ch04": "p2-ch04.html", "p2-ch05": "p2-ch05.html", "p2-ch06": "p2-ch06.html", "p2-ch07": "p2-ch07.html", "p2-ch08": "p2-ch08.html", "p2-ch09": "p2-ch09.html", "p2-ch10": "p2-ch10.html", "p3-ch01": "p3-ch01.html", "p3-ch02": "p3-ch02.html", "p3-ch03": "p3-ch03.html", "p3-ch04": "p3-ch04.html", "p3-ch05": "p3-ch05.html", "p3-ch06": "p3-ch06.html", "p3-ch07": "p3-ch07.html", "sup1-ch01": "sup1-ch01.html", "sup1-ch02": "sup1-ch02.html", "sup1-ch03": "sup1-ch03.html", "sup1-ch04": "sup1-ch04.html", "sup1-ch05": "sup1-ch05.html", "meas-ch01-pressure": "meas-ch01-pressure.html", "meas-ch02-psp": "meas-ch02-psp.html", "meas-ch03-thermocouple-rtd": "meas-ch03-thermocouple-rtd.html", "meas-ch04-ir-thermography": "meas-ch04-ir-thermography.html", "meas-ch05-heat-flux": "meas-ch05-heat-flux.html", "meas-ch06-hot-wire": "meas-ch06-hot-wire.html", "meas-ch07-schlieren-bos": "meas-ch07-schlieren-bos.html", "meas-ch08-interferometry": "meas-ch08-interferometry.html", "meas-ch09-piv-ptv": "meas-ch09-piv-ptv.html", "meas-ch10-ldv-lda": "meas-ch10-ldv-lda.html", "meas-ch11-plif": "meas-ch11-plif.html", "meas-ch13-lita-libs-raman": "meas-ch13-lita-libs-raman.html", "sup2-ch00": "sup2-ch00.html", "sup2-ch01": "sup2-ch01.html", "sup2-ch02": "sup2-ch02.html", "sup2-ch03": "sup2-ch03.html", "sup2-ch04": "sup2-ch04.html", "sup2-ch05": "sup2-ch05.html", "sup2-ch06": "sup2-ch06.html", "sup2-ch07": "sup2-ch07.html", "sup2-ch08": "sup2-ch08.html", "sup2-ch09": "sup2-ch09.html", "sup2-ch10": "sup2-ch10.html", "sup2-ch11": "sup2-ch11.html", "p4-ch01": "p4-ch01.html", "p4-ch02": "p4-ch02.html", "p4-ch03": "p4-ch03.html", "p4-ch04": "p4-ch04.html", "p4-ch05": "p4-ch05.html", "p4-ch06": "p4-ch06.html", "p4-ch07": "p4-ch07.html", "p4-ch08": "p4-ch08.html", "p4-ch09": "p4-ch09.html", "p4-ch10": "p4-ch10.html", "p4-prologue": "p4-prologue.html", "p5-ch01": "p5-ch01.html", "p5-ch02": "p5-ch02.html", "p5-ch03": "p5-ch03.html", "p5-ch04": "p5-ch04.html", "p5-ch05": "p5-ch05.html", "p5-ch06": "p5-ch06.html", "p5-ch07": "p5-ch07.html", "p5-ch08": "p5-ch08.html", "p5-prologue": "p5-prologue.html", "p6-prologue": "p6-prologue.html", "p6-ch01": "p6-ch01.html", "p6-ch02": "p6-ch02.html", "p6-ch03": "p6-ch03.html", "p6-ch04": "p6-ch04.html", "p6-ch05": "p6-ch05.html", "p6-ch06": "p6-ch06.html", "p7-prologue": "p7-prologue.html", "p7-ch01": "p7-ch01.html", "p7-ch02": "p7-ch02.html", "p7-ch03": "p7-ch03.html", "p7-ch04": "p7-ch04.html", "p7-ch05": "p7-ch05.html", "sup3-prologue": "sup3-prologue.html", "sup3-ch01": "sup3-ch01.html", "sup3-ch02": "sup3-ch02.html", "sup3-ch03": "sup3-ch03.html", "sup3-ch04": "sup3-ch04.html", "sup3-ch05": "sup3-ch05.html", "sup3-ch06": "sup3-ch06.html", "sup3-ch07": "sup3-ch07.html", "p10-prologue": "p10-prologue.html", "p10-ch01": "p10-ch01.html", "p10-ch02": "p10-ch02.html", "p10-ch03": "p10-ch03.html", "p10-ch04": "p10-ch04.html", "p10-ch05": "p10-ch05.html", "p10-ch06": "p10-ch06.html", "p10-ch07": "p10-ch07.html", "p10-ch08": "p10-ch08.html", "p11-prologue": "p11-prologue.html", "p11-ch01": "p11-ch01.html", "p11-ch02": "p11-ch02.html", "p11-ch03": "p11-ch03.html", "p11-ch04": "p11-ch04.html", "p11-ch05": "p11-ch05.html", "p11-ch06": "p11-ch06.html", "p12-prologue": "p12-prologue.html", "p12-ch01": "p12-ch01.html", "p12-ch02": "p12-ch02.html", "p12-ch03": "p12-ch03.html", "p12-ch04": "p12-ch04.html", "p12-ch05": "p12-ch05.html", "p12-ch06": "p12-ch06.html", "p13-prologue": "p13-prologue.html", "p13-ch01": "p13-ch01.html", "p13-ch02": "p13-ch02.html", "p13-ch03": "p13-ch03.html", "p13-ch04": "p13-ch04.html", "p13-ch05": "p13-ch05.html", "p13-ch06": "p13-ch06.html", "p14-prologue": "p14-prologue.html", "p14-ch01": "p14-ch01.html", "p14-ch02": "p14-ch02.html", "p14-ch03": "p14-ch03.html", "p14-ch04": "p14-ch04.html", "p14-ch05": "p14-ch05.html", "p14-ch06": "p14-ch06.html", "p14-ch07": "p14-ch07.html", "p15-prologue": "p15-prologue.html", "p15-ch01": "p15-ch01.html", "p15-ch02": "p15-ch02.html", "p15-ch03": "p15-ch03.html", "p15-ch04": "p15-ch04.html", "p15-ch05": "p15-ch05.html", "p15-ch06": "p15-ch06.html", "p15-ch07": "p15-ch07.html", "p16-prologue": "p16-prologue.html", "p16-ch01": "p16-ch01.html", "p16-ch02": "p16-ch02.html", "p16-ch03": "p16-ch03.html", "p16-ch04": "p16-ch04.html", "p16-ch05": "p16-ch05.html", "p16-ch06": "p16-ch06.html", "p16-ch07": "p16-ch07.html", "p16-ch08": "p16-ch08.html", "p16-ch09": "p16-ch09.html", "p17-prologue": "p17-prologue.html", "p17-ch01": "p17-ch01.html", "p17-ch02": "p17-ch02.html", "p17-ch03": "p17-ch03.html", "p17-ch04": "p17-ch04.html", "p17-ch05": "p17-ch05.html", "p17-ch06": "p17-ch06.html", "p17-ch07": "p17-ch07.html", "p17-ch08": "p17-ch08.html", "p17-ch09": "p17-ch09.html", "p18-prologue": "p18-prologue.html", "p18-ch01": "p18-ch01.html", "p18-ch02": "p18-ch02.html", "p18-ch03": "p18-ch03.html", "p18-ch04": "p18-ch04.html", "p18-ch05": "p18-ch05.html", "p18-ch06": "p18-ch06.html", "p20-prologue": "p20-prologue.html", "p20-ch01": "p20-ch01.html", "p20-ch02": "p20-ch02.html", "p20-ch03": "p20-ch03.html", "p20-ch04": "p20-ch04.html", "p20-ch05": "p20-ch05.html", "p20-ch06": "p20-ch06.html", "p20-ch07": "p20-ch07.html", "p21-ch01": "p21-ch01.html", "p21-ch02": "p21-ch02.html", "p21-ch17": "p21-ch17.html", "p21-ch03": "p21-ch03.html", "p21-ch04": "p21-ch04.html", "p21-ch05": "p21-ch05.html", "p21-ch06": "p21-ch06.html", "p21-ch07": "p21-ch07.html", "p21-ch08": "p21-ch08.html", "p21-ch09": "p21-ch09.html", "p21-ch10": "p21-ch10.html", "p21-ch11": "p21-ch11.html", "p21-ch12": "p21-ch12.html", "p21-ch16": "p21-ch16.html", "p21-ch18": "p21-ch18.html", "p21-ch19": "p21-ch19.html", "p21-ch20": "p21-ch20.html", "p21-ch21": "p21-ch21.html", "p21-ch22": "p21-ch22.html", "p21-ch23": "p21-ch23.html", "p21-ch24": "p21-ch24.html", "p21-ch25": "p21-ch25.html", "p21-ch13": "p21-ch13.html", "p22-prologue": "p22-prologue.html", "p22-ch01": "p22-ch01.html", "p22-ch02": "p22-ch02.html", "p22-ch03": "p22-ch03.html", "p22-ch04": "p22-ch04.html", "p22-ch05": "p22-ch05.html", "p22-ch06": "p22-ch06.html", "p23-prologue": "p23-prologue.html", "p23-ch01": "p23-ch01.html", "p23-ch02": "p23-ch02.html", "p23-ch03": "p23-ch03.html", "p23-ch04": "p23-ch04.html", "p23-ch05": "p23-ch05.html", "p23-ch06": "p23-ch06.html", "p24-prologue": "p24-prologue.html", "p24-ch01": "p24-ch01.html", "p24-ch02": "p24-ch02.html", "p24-ch03": "p24-ch03.html", "p24-ch04": "p24-ch04.html", "p24-ch05": "p24-ch05.html", "p24-ch06": "p24-ch06.html", "p25-prologue": "p25-prologue.html", "p25-ch01": "p25-ch01.html", "p25-ch02": "p25-ch02.html", "p25-ch03": "p25-ch03.html", "p25-ch04": "p25-ch04.html", "p25-ch05": "p25-ch05.html", "p26-prologue": "p26-prologue.html", "p26-ch01": "p26-ch01.html", "p26-ch02": "p26-ch02.html", "p26-ch03": "p26-ch03.html", "p26-ch04": "p26-ch04.html", "p26-ch05": "p26-ch05.html", "p26-ch06": "p26-ch06.html", "p27-prologue": "p27-prologue.html", "p27-ch01": "p27-ch01.html", "p27-ch02": "p27-ch02.html", "p27-ch03": "p27-ch03.html", "p27-ch04": "p27-ch04.html", "p27-ch05": "p27-ch05.html", "p27-ch06": "p27-ch06.html", "p28-prologue": "p28-prologue.html", "p28-ch01": "p28-ch01.html", "p28-ch02": "p28-ch02.html", "p28-ch03": "p28-ch03.html", "p28-ch04": "p28-ch04.html", "p28-ch05": "p28-ch05.html", "p28-ch06": "p28-ch06.html", "p28-ch07": "p28-ch07.html", "p28-ch08": "p28-ch08.html", "p2-ch11": "p3-ch01.html", "p2-ch12": "p3-ch02.html", "p2-ch13": "p3-ch03.html", "p2-ch14": "p3-ch04.html", "p2-ch15": "p3-ch05.html", "p2-ch16": "p3-ch06.html", "p2-ch17": "p3-ch07.html" };

  function routeHash() {
    var key = (location.hash || "").replace("#", "").toLowerCase();
    if (!MAP[key]) return;
    if (document.body.classList.contains("is-article")) return;
    location.replace(MAP[key]);
  }

  routeHash();
  window.addEventListener("hashchange", routeHash);
})();

  /* Figure lightbox v2 (2026-12-25) — fit ↔ 100% toggle, wheel/pinch zoom, drag pan, toolbar */
  (function () {
    var overlay = null, stage = null, imgEl = null, pctEl = null;
    var btnFit = null, btn100 = null;
    var state = null;
    var prevBodyOverflow = "";
    var savedFocus = null;
    var lastToggleAt = 0;

    var STEPS = [0.5, 0.75, 1, 1.5, 2, 3, 4];
    var MAX_SCALE = 4;
    var TAP_SLOP = 6;

    function mkBtn(cls, text, label) {
      var b = document.createElement("button");
      b.type = "button";
      b.className = "fig-zoom__btn " + cls;
      b.textContent = text;
      if (label) b.setAttribute("aria-label", label);
      return b;
    }

    function captionLabel(img) {
      var fig = img.closest ? img.closest("figure") : null;
      var cap = fig ? fig.querySelector("figcaption") : null;
      if (!cap) return "";
      var c = cap.cloneNode(true);
      var drop = c.querySelectorAll(".zoom-hint, .credit");
      for (var i = 0; i < drop.length; i++) drop[i].remove();
      var t = (c.textContent || "").replace(/\s+/g, " ").trim();
      t = t.split(" — ")[0];
      if (t.length > 68) t = t.slice(0, 67) + "…";
      return t;
    }

    function computeFit() {
      if (!stage) return 1;
      var k = Math.min((stage.clientWidth - 16) / state.nw, (stage.clientHeight - 16) / state.nh);
      if (!isFinite(k) || k <= 0) k = 1;
      return Math.min(1, k);
    }

    function render() {
      if (!stage || !state) return;
      var sw = stage.clientWidth, sh = stage.clientHeight;
      var w = state.nw * state.scale, h = state.nh * state.scale;
      if (w <= sw) state.tx = (sw - w) / 2;
      else state.tx = Math.min(0, Math.max(sw - w, state.tx));
      if (h <= sh) state.ty = (sh - h) / 2;
      else state.ty = Math.min(0, Math.max(sh - h, state.ty));
      imgEl.style.width = w + "px";
      imgEl.style.height = h + "px";
      state.sw = sw; state.sh = sh;
      imgEl.style.transform = "translate3d(" + Math.round(state.tx) + "px," + Math.round(state.ty) + "px,0)";
      if (pctEl) pctEl.textContent = Math.round(state.scale * 100) + "%";
      var isFit = state.mode === "fit";
      if (btnFit) btnFit.setAttribute("aria-pressed", isFit ? "true" : "false");
      if (btn100) btn100.setAttribute("aria-pressed", !isFit && Math.abs(state.scale - 1) < 0.005 ? "true" : "false");
      stage.classList.toggle("is-zoomed", !isFit);
    }

    function setFit() {
      state.fit = computeFit();
      state.scale = state.fit;
      state.mode = "fit";
      render();
    }

    function zoomTo(ns, cx, cy) {
      if (!state) return;
      ns = Math.max(state.fit, Math.min(MAX_SCALE, ns));
      if (cx == null || cy == null) { cx = stage.clientWidth / 2; cy = stage.clientHeight / 2; }
      var u = (cx - state.tx) / state.scale;
      var v = (cy - state.ty) / state.scale;
      state.scale = ns;
      state.tx = cx - u * ns;
      state.ty = cy - v * ns;
      state.mode = ns <= state.fit + 1e-6 ? "fit" : "free";
      render();
    }

    function stepZoom(dir) {
      if (!state) return;
      var cur = state.scale, target = null, i;
      if (dir > 0) {
        for (i = 0; i < STEPS.length; i++) { if (STEPS[i] > cur * 1.02) { target = STEPS[i]; break; } }
        if (target == null) target = MAX_SCALE;
      } else {
        for (i = STEPS.length - 1; i >= 0; i--) { if (STEPS[i] < cur * 0.98) { target = STEPS[i]; break; } }
        if (target == null) target = state.fit;
      }
      if (target < state.fit) target = state.fit;
      zoomTo(target);
    }

    function toggleZoomAt(cx, cy) {
      if (!state) return;
      var now = Date.now();
      if (now - lastToggleAt < 320) return;
      lastToggleAt = now;
      if (state.mode === "fit" || state.scale <= state.fit + 1e-4) {
        var target = state.fit < 0.97 ? 1 : 2;
        zoomTo(target, cx, cy);
      } else {
        setFit();
      }
    }

    function panBy(dx, dy) {
      if (!state) return;
      state.tx += dx; state.ty += dy;
      render();
    }

    function closeZoom() {
      if (!overlay) return;
      document.removeEventListener("keydown", onKey, true);
      window.removeEventListener("resize", onResize);
      overlay.remove();
      overlay = null; stage = null; imgEl = null; pctEl = null; btnFit = null; btn100 = null; state = null;
      pointers = {}; panStart = null; pinch = null;
      document.body.style.overflow = prevBodyOverflow;
      document.documentElement.classList.remove("is-figzoom");
      if (savedFocus && savedFocus.focus) { try { savedFocus.focus({ preventScroll: true }); } catch (e) {} }
      savedFocus = null;
    }

    /* ---- pointer / touch state ---- */
    var pointers = {}, panStart = null, pinch = null;
    var moved = false, downOnImage = false, downT = 0;

    function stagePoint(ev) {
      var r = stage.getBoundingClientRect();
      return { x: ev.clientX - r.left, y: ev.clientY - r.top };
    }

    function startPinch() {
      var ids = Object.keys(pointers);
      if (ids.length < 2 || !state) { pinch = null; return; }
      var a = pointers[ids[0]], b = pointers[ids[1]];
      var p = stagePoint({ clientX: (a.x + b.x) / 2, clientY: (a.y + b.y) / 2 });
      pinch = {
        d: Math.max(1, Math.hypot(a.x - b.x, a.y - b.y)),
        scale: state.scale,
        u: (p.x - state.tx) / state.scale,
        v: (p.y - state.ty) / state.scale
      };
      moved = true;
    }

    function updatePinch() {
      if (!pinch) { startPinch(); return; }
      var ids = Object.keys(pointers);
      if (ids.length < 2 || !state) return;
      var a = pointers[ids[0]], b = pointers[ids[1]];
      var d = Math.max(1, Math.hypot(a.x - b.x, a.y - b.y));
      var p = stagePoint({ clientX: (a.x + b.x) / 2, clientY: (a.y + b.y) / 2 });
      var ns = Math.max(state.fit, Math.min(MAX_SCALE, pinch.scale * d / pinch.d));
      state.scale = ns;
      state.mode = ns <= state.fit + 1e-6 ? "fit" : "free";
      state.tx = p.x - pinch.u * ns;
      state.ty = p.y - pinch.v * ns;
      render();
    }

    function onPointerDown(ev) {
      if (ev.pointerType === "mouse" && ev.button !== 0) return;
      if (ev.target !== imgEl && ev.target !== stage) return;
      try { stage.setPointerCapture(ev.pointerId); } catch (e) {}
      pointers[ev.pointerId] = { x: ev.clientX, y: ev.clientY };
      var ids = Object.keys(pointers);
      if (ids.length === 1) {
        moved = false;
        downOnImage = ev.target === imgEl;
        downT = Date.now();
        panStart = { id: ev.pointerId, x: ev.clientX, y: ev.clientY, tx: state.tx, ty: state.ty };
        stage.classList.add("is-grabbing");
      } else if (ids.length === 2) {
        panStart = null;
        startPinch();
      }
      ev.preventDefault();
    }

    function onPointerMove(ev) {
      var p = pointers[ev.pointerId];
      if (!p) return;
      p.x = ev.clientX; p.y = ev.clientY;
      var n = Object.keys(pointers).length;
      if (n >= 2) { updatePinch(); ev.preventDefault(); return; }
      if (panStart && panStart.id === ev.pointerId) {
        var dx = ev.clientX - panStart.x, dy = ev.clientY - panStart.y;
        if (!moved && (Math.abs(dx) > TAP_SLOP || Math.abs(dy) > TAP_SLOP)) moved = true;
        if (moved) {
          state.tx = panStart.tx + dx;
          state.ty = panStart.ty + dy;
          render();
        }
        ev.preventDefault();
      }
    }

    function onPointerUp(ev) {
      if (!pointers[ev.pointerId]) return;
      var wasPan = panStart && panStart.id === ev.pointerId;
      delete pointers[ev.pointerId];
      var ids = Object.keys(pointers);
      if (ids.length === 0) {
        stage.classList.remove("is-grabbing");
        if (wasPan && !moved && !pinch && ev.type === "pointerup" && Date.now() - downT < 600) {
          if (downOnImage) {
            var pt = stagePoint(ev);
            toggleZoomAt(pt.x, pt.y);
          } else {
            closeZoom();
          }
        }
        panStart = null;
        pinch = null;
        moved = false;
      } else if (ids.length === 1) {
        var id = ids[0];
        panStart = { id: id, x: pointers[id].x, y: pointers[id].y, tx: state.tx, ty: state.ty };
        pinch = null;
        moved = true;
      }
    }

    function onWheel(ev) {
      if (!state) return;
      ev.preventDefault();
      var pt = stagePoint(ev);
      var dy = ev.deltaY;
      if (ev.deltaMode === 1) dy *= 16;
      else if (ev.deltaMode === 2) dy *= stage.clientHeight;
      var factor = Math.exp(-dy * (ev.ctrlKey ? 0.01 : 0.0016));
      var ns = Math.max(state.fit, Math.min(MAX_SCALE, state.scale * factor));
      if (Math.abs(ns - state.scale) < 1e-5) return;
      zoomTo(ns, pt.x, pt.y);
    }

    function onKey(ev) {
      if (!overlay) return;
      var k = ev.key;
      if (k === "Escape") { ev.preventDefault(); ev.stopPropagation(); closeZoom(); return; }
      if (k === "+" || k === "=" || k === "Add") { ev.preventDefault(); stepZoom(1); return; }
      if (k === "-" || k === "_" || k === "Subtract") { ev.preventDefault(); stepZoom(-1); return; }
      if (k === "0") { ev.preventDefault(); setFit(); return; }
      if (k === "1") { ev.preventDefault(); zoomTo(1); return; }
      if (k === "ArrowLeft") { ev.preventDefault(); panBy(80, 0); return; }
      if (k === "ArrowRight") { ev.preventDefault(); panBy(-80, 0); return; }
      if (k === "ArrowUp") { ev.preventDefault(); panBy(0, 80); return; }
      if (k === "ArrowDown") { ev.preventDefault(); panBy(0, -80); return; }
    }

    function onResize() {
      if (!overlay || !state) return;
      var sw = stage.clientWidth, sh = stage.clientHeight;
      var u = (state.sw / 2 - state.tx) / state.scale;
      var v = (state.sh / 2 - state.ty) / state.scale;
      state.fit = computeFit();
      if (state.mode === "fit") {
        state.scale = state.fit;
      } else {
        state.scale = Math.max(state.fit, Math.min(MAX_SCALE, state.scale));
        state.mode = state.scale <= state.fit + 1e-6 ? "fit" : "free";
        state.tx = sw / 2 - u * state.scale;
        state.ty = sh / 2 - v * state.scale;
      }
      render();
    }

    function openZoom(src, alt, natW, natH, label, trigger) {
      closeZoom();
      savedFocus = trigger || document.activeElement;
      prevBodyOverflow = document.body.style.overflow;
      document.body.style.overflow = "hidden";
      document.documentElement.classList.add("is-figzoom");

      overlay = document.createElement("div");
      overlay.className = "fig-zoom";
      overlay.setAttribute("role", "dialog");
      overlay.setAttribute("aria-modal", "true");
      overlay.setAttribute("aria-label", "그림 크게 보기 — 확대·이동·원본 보기");
      overlay.setAttribute("tabindex", "-1");

      stage = document.createElement("div");
      stage.className = "fig-zoom__stage";
      imgEl = document.createElement("img");
      imgEl.className = "fig-zoom__img";
      imgEl.src = src;
      imgEl.alt = alt || "";
      imgEl.draggable = false;
      imgEl.setAttribute("draggable", "false");
      stage.appendChild(imgEl);
      overlay.appendChild(stage);

      var top = document.createElement("div");
      top.className = "fig-zoom__top";
      var titles = document.createElement("div");
      titles.className = "fig-zoom__titles";
      var ttl = document.createElement("span");
      ttl.className = "fig-zoom__title";
      ttl.textContent = label || "그림 크게 보기";
      var help = document.createElement("span");
      help.className = "fig-zoom__help";
      help.textContent = "휠·핀치로 확대 · 드래그로 이동 · 더블클릭 100% · Esc 닫기";
      titles.appendChild(ttl);
      titles.appendChild(help);
      top.appendChild(titles);

      var topbtns = document.createElement("div");
      topbtns.className = "fig-zoom__topbtns";
      var orig = document.createElement("a");
      orig.className = "fig-zoom__btn fig-zoom__btn--link";
      orig.href = src;
      orig.target = "_blank";
      orig.rel = "noopener";
      orig.textContent = "원본 새 탭";
      orig.setAttribute("aria-label", "원본 이미지를 새 탭에서 열기");
      var closeBtn = mkBtn("fig-zoom__close", "×", "닫기 (Esc)");
      topbtns.appendChild(orig);
      topbtns.appendChild(closeBtn);
      top.appendChild(topbtns);
      overlay.appendChild(top);

      var bar = document.createElement("div");
      bar.className = "fig-zoom__bar";
      bar.setAttribute("role", "toolbar");
      bar.setAttribute("aria-label", "확대·축소");
      var bOut = mkBtn("fig-zoom__btn--icon", "−", "축소 (−)");
      pctEl = document.createElement("span");
      pctEl.className = "fig-zoom__pct";
      pctEl.setAttribute("aria-live", "polite");
      pctEl.textContent = "맞춤";
      var bIn = mkBtn("fig-zoom__btn--icon", "+", "확대 (+)");
      var sep = document.createElement("span");
      sep.className = "fig-zoom__sep";
      btnFit = mkBtn("fig-zoom__btn--mode", "맞춤", "화면에 맞춤 (0)");
      btnFit.setAttribute("aria-pressed", "true");
      btn100 = mkBtn("fig-zoom__btn--mode", "100%", "원본 크기 1:1 (1)");
      btn100.setAttribute("aria-pressed", "false");
      bar.appendChild(bOut);
      bar.appendChild(pctEl);
      bar.appendChild(bIn);
      bar.appendChild(sep);
      bar.appendChild(btnFit);
      bar.appendChild(btn100);
      overlay.appendChild(bar);

      document.body.appendChild(overlay);

      state = { nw: natW, nh: natH, scale: 1, fit: 1, tx: 0, ty: 0, sw: stage.clientWidth, sh: stage.clientHeight, mode: "fit" };

      closeBtn.addEventListener("click", function (ev) { ev.preventDefault(); closeZoom(); });
      bOut.addEventListener("click", function (ev) { ev.preventDefault(); stepZoom(-1); });
      bIn.addEventListener("click", function (ev) { ev.preventDefault(); stepZoom(1); });
      btnFit.addEventListener("click", function (ev) { ev.preventDefault(); setFit(); });
      btn100.addEventListener("click", function (ev) { ev.preventDefault(); zoomTo(1); });
      pctEl.addEventListener("click", function (ev) {
        ev.preventDefault();
        toggleZoomAt(stage.clientWidth / 2, stage.clientHeight / 2);
      });

      stage.addEventListener("pointerdown", onPointerDown, { passive: false });
      stage.addEventListener("pointermove", onPointerMove, { passive: false });
      stage.addEventListener("pointerup", onPointerUp);
      stage.addEventListener("pointercancel", onPointerUp);
      stage.addEventListener("wheel", onWheel, { passive: false });
      stage.addEventListener("dragstart", function (ev) { ev.preventDefault(); });
      stage.addEventListener("contextmenu", function (ev) { ev.preventDefault(); });
      document.addEventListener("keydown", onKey, true);
      window.addEventListener("resize", onResize);
      window.addEventListener("orientationchange", onResize);

      imgEl.addEventListener("load", function () {
        if (!state || !imgEl) return;
        if (imgEl.naturalWidth && (imgEl.naturalWidth !== state.nw || imgEl.naturalHeight !== state.nh)) {
          state.nw = imgEl.naturalWidth; state.nh = imgEl.naturalHeight;
          setFit();
        }
      });

      setFit();
      try { overlay.focus({ preventScroll: true }); } catch (e) { overlay.focus(); }
    }

    /* open on click/tap of any sheet diagram or photo */
    document.addEventListener("click", function (ev) {
      var img = ev.target.closest ? ev.target.closest("figure.diagram.sheet img, figure.photo img") : null;
      if (!img) return;
      if (overlay) return;
      ev.preventDefault();
      var nw = img.naturalWidth, nh = img.naturalHeight;
      if (!nw || !nh) return;
      openZoom(img.currentSrc || img.src, img.alt, nw, nh, captionLabel(img), img);
    });

    /* keyboard open (Enter / Space on a focused zoomable figure) */
    document.addEventListener("keydown", function (ev) {
      if (overlay) return;
      if (ev.key !== "Enter" && ev.key !== " ") return;
      var t = ev.target;
      if (!t || !t.matches || !t.matches("figure.diagram.sheet img.zoomable, figure.photo img.zoomable")) return;
      ev.preventDefault();
      var nw = t.naturalWidth, nh = t.naturalHeight;
      if (!nw || !nh) return;
      openZoom(t.currentSrc || t.src, t.alt, nw, nh, captionLabel(t), t);
    });

    function initHints() {
      var figs = document.querySelectorAll("figure.diagram.sheet, figure.photo");
      for (var i = 0; i < figs.length; i++) {
        var im = figs[i].querySelector("img");
        var cap = figs[i].querySelector("figcaption");
        if (!im) continue;
        im.classList.add("zoomable");
        im.title = "클릭(탭)하면 크게 볼 수 있습니다";
        im.setAttribute("tabindex", "0");
        im.setAttribute("role", "button");
        im.setAttribute("aria-label", (im.alt ? im.alt.slice(0, 120) + " — " : "") + "클릭하면 크게 보기");
        if (cap && !cap.querySelector(".zoom-hint")) {
          var sp = document.createElement("span");
          sp.className = "zoom-hint";
          sp.textContent = "그림을 클릭(탭)하면 크게 볼 수 있습니다 — 확대·이동·원본 보기";
          cap.appendChild(sp);
        }
      }
    }
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", initHints);
    else initHints();
  })();


  /* Explorer folder tree on the home page: all folders start open (<details open>),
     each folder can be collapsed by its caret/folder row, "모두 펼치기/모두 접기"
     collapse the whole tree, and the collapsed set is remembered in localStorage. */
  (function () {
    var tree = document.getElementById("explorer-tree");
    if (!tree) return;
    var side = document.getElementById("explorer-side");
    /* v4: 4책·10권·27편+별책+★ 챌린지 3책(축소형·실현형·비교) 계층 트리 — 챌린지 3책은 중간 폴더 없이 책 아래에 장 파일을 바로 나열(평탄화) — data-tree 키가 바뀌어 저장 상태를 새로 시작한다 */
    var KEY = "thermo-blog-explorer-tree-v4";
    var folders = Array.prototype.slice.call(tree.querySelectorAll("details"));

    function readState() {
      try {
        var raw = localStorage.getItem(KEY);
        if (!raw) return null;
        var obj = JSON.parse(raw);
        return obj && typeof obj === "object" ? obj : null;
      } catch (e) { return null; }
    }

    function saveState() {
      var obj = {};
      for (var i = 0; i < folders.length; i++) {
        var k = folders[i].getAttribute("data-tree");
        if (k) obj[k] = folders[i].open;
      }
      try { localStorage.setItem(KEY, JSON.stringify(obj)); } catch (e) {}
    }

    var saved = readState();
    if (saved) {
      for (var i = 0; i < folders.length; i++) {
        var key = folders[i].getAttribute("data-tree");
        if (key && typeof saved[key] === "boolean") folders[i].open = saved[key];
      }
    }

    for (var j = 0; j < folders.length; j++) {
      folders[j].addEventListener("toggle", saveState);
    }

    var buttons = document.querySelectorAll("[data-tree-action]");
    for (var b = 0; b < buttons.length; b++) {
      buttons[b].addEventListener("click", function () {
        var expand = this.getAttribute("data-tree-action") === "expand";
        for (var n = 0; n < folders.length; n++) folders[n].open = expand;
        saveState();
        tree.scrollTop = 0;
      });
    }

    var toggle = side ? side.querySelector(".explorer__toggle") : null;
    var toggleLabel = toggle ? toggle.querySelector(".explorer__toggle-label") : null;

    function setPanel(open) {
      if (!side || !toggle) return;
      if (open) side.classList.add("is-open");
      else side.classList.remove("is-open");
      toggle.setAttribute("aria-expanded", open ? "true" : "false");
      if (toggleLabel) toggleLabel.textContent = open ? "목차 접기" : "목차 펼치기";
    }

    if (toggle) {
      toggle.addEventListener("click", function () {
        setPanel(!side.classList.contains("is-open"));
      });
    }

    function isNarrow() {
      return window.matchMedia("(max-width: 960px)").matches;
    }

    // jump without the page's CSS smooth-scroll animation
    function jumpToTop() {
      var rootEl = document.documentElement;
      var prev = rootEl.style.scrollBehavior;
      rootEl.style.scrollBehavior = "auto";
      window.scrollTo(0, 0);
      rootEl.style.scrollBehavior = prev;
    }

    function revealHash() {
      var id = (location.hash || "").replace(/^#/, "");
      if (!id) return;
      try { id = decodeURIComponent(id); } catch (e) {}
      var el = document.getElementById(id);
      if (!el) return;
      var target = el.closest ? el.closest("details") : null;
      if (!target || !tree.contains(target)) return;
      var p = target;
      while (p) {
        if (p.tagName === "DETAILS") p.open = true;
        p = p.parentElement;
      }
      // a destination folder (index.html#p2-outline etc.) opens with its chapters visible
      var inner = target.querySelectorAll("details");
      for (var s = 0; s < inner.length; s++) inner[s].open = true;
      saveState();
      if (isNarrow()) setPanel(true);
      target.classList.remove("is-flash");
      void target.offsetWidth;
      target.classList.add("is-flash");
      window.setTimeout(function () {
        var tr = tree.getBoundingClientRect();
        var er = target.getBoundingClientRect();
        tree.scrollTop = Math.max(0, tree.scrollTop + (er.top - tr.top) - 8);
        jumpToTop();
        window.setTimeout(function () {
          if (window.scrollY > 0) jumpToTop();
        }, 420);
      }, 40);
    }

    window.addEventListener("hashchange", revealHash);
    window.addEventListener("load", revealHash);
    window.addEventListener("pageshow", function (ev) { if (ev.persisted) revealHash(); });
    revealHash();

    // mark the current file when the tree is reused on a chapter page
    var here = (location.pathname.split("/").pop() || "").toLowerCase();
    if (here) {
      var links = tree.querySelectorAll("a[href]");
      for (var a = 0; a < links.length; a++) {
        if ((links[a].getAttribute("href") || "").toLowerCase() === here) {
          links[a].setAttribute("aria-current", "page");
        }
      }
    }
  })();
