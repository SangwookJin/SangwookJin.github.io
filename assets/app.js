/* Theme toggle + hash shortcuts (#prologue/#ch01~#ch16/#p2-prologue/#p2-ch01~#p2-ch10/#p3-ch01~#p3-ch07/#sup1-ch01~#sup1-ch05/#sup2-ch01~#sup2-ch06/#p4-ch01~#p4-ch07/#appendix → 장 페이지) */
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

  /* Short share links on the home page: /#prologue, /#ch01 ~ /#ch14, /#p2-prologue, /#p2-ch01 ~ /#p2-ch10, /#p3-ch01 ~ /#p3-ch07, /#sup1-ch01 ~ /#sup1-ch05, /#sup2-ch01 ~ /#sup2-ch03, /#appendix */
  var MAP = { prologue: "prologue.html", "p2-prologue": "p2-prologue.html", appendix: "appendix.html", ch01: "ch01.html", ch02: "ch02.html", ch03: "ch03.html", ch04: "ch04.html", ch05: "ch05.html", ch06: "ch06.html", ch07: "ch07.html", ch08: "ch08.html", ch09: "ch09.html", ch10: "ch10.html", ch11: "ch11.html", ch12: "ch12.html", ch13: "ch13.html", ch14: "ch14.html", ch15: "ch15.html", ch16: "ch16.html", "p2-ch01": "p2-ch01.html", "p2-ch02": "p2-ch02.html", "p2-ch03": "p2-ch03.html", "p2-ch04": "p2-ch04.html", "p2-ch05": "p2-ch05.html", "p2-ch06": "p2-ch06.html", "p2-ch07": "p2-ch07.html", "p2-ch08": "p2-ch08.html", "p2-ch09": "p2-ch09.html", "p2-ch10": "p2-ch10.html", "p3-ch01": "p3-ch01.html", "p3-ch02": "p3-ch02.html", "p3-ch03": "p3-ch03.html", "p3-ch04": "p3-ch04.html", "p3-ch05": "p3-ch05.html", "p3-ch06": "p3-ch06.html", "p3-ch07": "p3-ch07.html", "sup1-ch01": "sup1-ch01.html", "sup1-ch02": "sup1-ch02.html", "sup1-ch03": "sup1-ch03.html", "sup1-ch04": "sup1-ch04.html", "sup1-ch05": "sup1-ch05.html", "sup2-ch01": "sup2-ch01.html", "sup2-ch02": "sup2-ch02.html", "sup2-ch03": "sup2-ch03.html", "sup2-ch04": "sup2-ch04.html", "sup2-ch05": "sup2-ch05.html", "sup2-ch06": "sup2-ch06.html", "p4-ch01": "p4-ch01.html", "p4-ch02": "p4-ch02.html", "p4-ch03": "p4-ch03.html", "p4-ch04": "p4-ch04.html", "p4-ch05": "p4-ch05.html", "p4-ch06": "p4-ch06.html", "p4-ch07": "p4-ch07.html", "p2-ch11": "p3-ch01.html", "p2-ch12": "p3-ch02.html", "p2-ch13": "p3-ch03.html", "p2-ch14": "p3-ch04.html", "p2-ch15": "p3-ch05.html", "p2-ch16": "p3-ch06.html", "p2-ch17": "p3-ch07.html" };

  function routeHash() {
    var key = (location.hash || "").replace("#", "").toLowerCase();
    if (!MAP[key]) return;
    if (document.body.classList.contains("is-article")) return;
    location.replace(MAP[key]);
  }

  routeHash();
  window.addEventListener("hashchange", routeHash);
})();
