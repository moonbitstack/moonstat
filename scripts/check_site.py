#!/usr/bin/env python3
"""Static and artifact checks for the moonstat documentation site.

Usage: python3 scripts/check_site.py [--engine docs/engine/moonstat.js]
"""

import argparse
import html
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DOCS = ROOT / "docs"
PAGES = ["index.html", "guide.html", "api.html", "lab.html"]
PACKAGES = ["moonstat", "spec", "dist", "infer", "hyp", "resample", "glm", "ts", "bayes", "causal", "metrics", "laws"]

problems = []


def check(condition, message):
    if not condition:
        problems.append(message)


def read(path):
    return path.read_text(encoding="utf-8")


def strip_tags(text):
    return html.unescape(re.sub(r"<[^>]+>", "", text))


def css_braced_range(text, start):
    depth = 0
    i = start
    while i < len(text):
        if text[i] == "{":
            depth += 1
        elif text[i] == "}":
            depth -= 1
            if depth == 0:
                return start, i + 1
        i += 1
    return start, len(text)


def check_scrollbars(css):
    check("::-webkit-scrollbar" in css, "theme.css: missing custom webkit scrollbar rules")
    check("scrollbar-width" in css and "scrollbar-color" in css, "theme.css: missing standard scrollbar fallback")
    guard = re.search(r"@supports\s+not\s+selector\(::-webkit-scrollbar\)\s*\{", css)
    check(bool(guard), "theme.css: standard scrollbar props are not inside @supports not selector(::-webkit-scrollbar)")
    if guard:
        start, end = css_braced_range(css, guard.start())
        for prop in ("scrollbar-width", "scrollbar-color"):
            for m in re.finditer(prop + r"\s*:", css):
                check(start <= m.start() < end, f"theme.css: {prop} used outside the @supports not selector guard at offset {m.start()}")
    check("@supports selector(::-webkit-scrollbar)" in css, "theme.css: missing @supports selector(::-webkit-scrollbar) block")


def check_css():
    css = read(DOCS / "assets" / "theme.css")
    check_scrollbars(css)
    for token in ("user-select: none", "user-select: text", "font-variant-ligatures: no-contextual", "-webkit-user-drag: none"):
        check(token in css, f"theme.css: missing rule `{token}`")
    check("prefers-reduced-motion" in css, "theme.css: missing prefers-reduced-motion handling")
    check("@media (max-width: 430px)" in css or "max-width: 390px" in css, "theme.css: missing narrow-phone breakpoint")
    for selector, body in re.findall(r"([^{}]+)\{([^{}]*)\}", css):
        has_side = ("border-left:" in body or "border-top:" in body or "border-left-color:" in body or "border-top-color:" in body)
        if has_side and "border-radius" in body:
            problems.append(f"theme.css: single-side colour bar combined with border-radius in `{selector.strip()[:60]}`")
    check("@media (prefers-reduced-motion: no-preference)" in css, "theme.css: animations should be opt-in for motion-safe users")


def check_logo():
    path = DOCS / "assets" / "logo.svg"
    check(path.exists(), "docs/assets/logo.svg missing")
    if not path.exists():
        return
    svg = read(path)
    check(svg.lstrip().startswith("<?xml") or svg.lstrip().startswith("<svg"), "logo.svg: unexpected root")
    check("xmlns=\"http://www.w3.org/2000/svg\"" in svg, "logo.svg: missing SVG namespace")
    check("<rect" not in svg, "logo.svg: logo should not sit inside a rectangle container")
    check(svg.count("C") >= 3, "logo.svg: expected smooth cubic curves")
    check("linearGradient" in svg and "circle" in svg, "logo.svg: expected silk gradient and sample-dot accent")


def check_common_page(name):
    path = DOCS / name
    check(path.exists(), f"docs/{name} missing")
    if not path.exists():
        return
    text = read(path)
    check('<html lang="en"' in text, f"{name}: static HTML must default to <html lang=\"en\">")
    check('name="viewport"' in text, f"{name}: missing viewport meta")
    check('<link rel="icon"' in text and "data:image/svg+xml," in text, f"{name}: missing favicon data URI")
    icon = re.search(r'<link rel="icon" href="([^"]+)"', text)
    if icon:
        href = icon.group(1)
        check("xmlns='http://www.w3.org/2000/svg'" in href, f"{name}: favicon data URI must carry single-quoted xmlns")
        check('"' not in href, f"{name}: favicon data URI must use single quotes internally")
    check("assets/logo.svg" in text, f"{name}: header logo is not wired to assets/logo.svg")
    check(text.count('href="https://github.com/moonbitstack/moonstat"') >= 2, f"{name}: expected GitHub entry links at top and bottom")
    for href in ("index.html", "guide.html", "api.html", "lab.html"):
        check(href in text, f"{name}: missing navigation target {href}")
    check('aria-current="page"' in text, f"{name}: missing current-page nav marker")
    check(text.count('class="opt"') == 4, f"{name}: expected four theme options")
    for opt in ("system", "light", "dark", "scheduled"):
        check(f'data-theme-opt="{opt}"' in text, f"{name}: missing theme option {opt}")
    check('id="tz-input"' in text and 'id="tz-list"' in text, f"{name}: missing IANA timezone picker")
    check('data-lang-set="en"' in text and 'data-lang-set="zh"' in text, f"{name}: missing language switch")
    check("assets/theme.css" in text and "assets/site.js" in text, f"{name}: missing shared assets")
    check(text.count("<!--gen:version-->") >= 1, f"{name}: missing generated version marker")
    # Emoji should not be used as UI ornament.
    emoji = re.findall(r"[\U0001F300-\U0001FAFF\u2600-\u27BF]", text)
    check(not emoji, f"{name}: unexpected emoji characters {emoji[:3]}")
    # Local links resolve.
    for m in re.finditer(r'(?:href|src)="([^"#][^"]*)"', text):
        target = m.group(1)
        if re.match(r"^(https?:|mailto:|data:|javascript:)", target):
            continue
        base = target.split("#")[0].split("?")[0]
        if not base:
            continue
        resolved = (DOCS / base).resolve()
        check(resolved.exists(), f"{name}: broken local reference {target}")


def check_assets_js():
    js = read(DOCS / "assets" / "site.js")
    for token in ("navigator.languages", "navigator.language", "sessionStorage", "moonstat:theme", "moonstat:lang",
                  "Intl.DateTimeFormat", "timeZone", "prefers-color-scheme", "scheduled",
                  "at-top", "dragstart", "keydown", "isSelectAll"):
        check(token in js or token in css_plus(), f"site.js: missing behaviour token {token}")
    check("hour < 7 || hour >= 19" in js, "site.js: scheduled theme must switch at 07:00 and 19:00")
    check("navigator.clipboard" in js, "site.js: missing copy control support")
    check("moonstat:lang" in js, "site.js: missing language event")
    api_js = read(DOCS / "assets" / "api.js")
    check("api-search" in api_js and "dataset.search" in api_js, "api.js: missing search filter")
    lab_js = read(DOCS / "assets" / "lab.js")
    for token in ("moonstat_analyze", "../engine/moonstat.js", "moonstat_dist_curve")[:-1]:
        check(token in lab_js, f"lab.js: missing engine token {token}")
    check("Math.exp" not in lab_js and "erf" not in lab_js, "lab.js: statistical logic must live in the MoonBit engine, not the page")
    check("new URL(\"../engine/moonstat.js\", import.meta.url)" in lab_js, "lab.js: engine must load from docs/engine/moonstat.js")


def css_plus():
    return read(DOCS / "assets" / "theme.css")


def check_pages_content():
    index = read(DOCS / "index.html")
    guide = read(DOCS / "guide.html")
    lab = read(DOCS / "lab.html")
    api = read(DOCS / "api.html")
    check("fig--hero" in index and "<table class=\"booktabs\">" in index, "index.html: missing hero figure or booktabs table")
    check("id=\"sample-a\"" in lab and "id=\"sample-b\"" in lab and "id=\"alpha\"" in lab and "id=\"chart-dist\"" in lab, "lab.html: missing lab controls or charts")
    check("data-lang=\"mbt\"" in guide and "outputblock" in guide, "guide.html: missing compiled listings and outputs")
    check('id="api-search"' in api, "api.html: missing search field")
    check('id="pkg-moonstat"' in api and all(f'id="pkg-{p}"' in api for p in PACKAGES), "api.html: missing package section")
    # All API entries carry descriptions.
    entries = re.findall(r'<article class="api-item[^>]*>.*?</article>', api, re.S)
    check(len(entries) >= 400, f"api.html: expected hundreds of API entries, found {len(entries)}")
    for entry in entries:
        if 'class="api-desc"' not in entry and 'class="api-fields"' not in entry:
            headings = re.search(r"<code>([^<]+)</code>", entry)
            problems.append(f"api.html: entry without description: {headings.group(1) if headings else entries.index(entry)}")
            break


def check_api_completeness():
    api_html = read(DOCS / "api.html")
    api_text = strip_tags(api_html)
    api_norm = re.sub(r"\s+", " ", api_text)
    missing = []
    total = 0
    dirs = [ROOT / "src"] + sorted(p for p in (ROOT / "src").iterdir() if p.is_dir() and (p / "pkg.generated.mbti").exists())
    for directory in dirs:
        mbti = directory / "pkg.generated.mbti"
        if not mbti.exists():
            continue
        for raw in read(mbti).splitlines():
            line = raw.strip()
            if not line.startswith("pub "):
                continue
            total += 1
            needle = re.sub(r"\s+", " ", line)
            if needle not in api_norm:
                missing.append(f"{mbti.relative_to(ROOT).as_posix()}: {line[:90]}")
    check(not missing, "api.html: missing public declarations: " + "; ".join(missing[:5]))
    ids = re.findall(r'id="(api-[^"]+)"', api_html)
    check(len(ids) == len(set(ids)), "api.html: duplicate anchors")


def check_generated_markers():
    mod = read(ROOT / "moon.mod")
    version = re.search(r'^version\s*=\s*"([^"]+)"', mod, re.M).group(1)
    expected = {
        "version": version,
        "packages": str(len(PACKAGES)),
        "continuous": "24",
        "discrete": "10",
    }
    api = read(DOCS / "api.html")
    m = re.search(r'id="api-count"[^>]*>(.*?)<', api)
    count_items = len(re.findall(r'<article class="api-item', api))
    check(m is not None, "api.html: missing api count element")
    check(f'{count_items}' in api, "api.html: item count marker mismatch")
    expected["api_items"] = str(count_items)
    for name in ("index.html", "guide.html", "lab.html"):
        text = read(DOCS / name)
        for key, value in expected.items():
            for m2 in re.finditer(r"<!--gen:" + key + r"-->([^<]*)<!--/gen-->", text):
                check(m2.group(1) == value, f"{name}: stale generated marker {key}={m2.group(1)!r}, expected {value!r}")
    for key in ("version", "packages"):
        check(re.search(r"<!--gen:" + key + r"-->", read(DOCS / "index.html")) is not None, f"index.html: missing generated marker {key}")


def check_readme():
    text = read(ROOT / "README.md")
    head = text[:4000]
    for url in ("https://moonbitstack.github.io/moonstat/", "https://moonbitstack.github.io/moonstat/guide.html",
                "https://moonbitstack.github.io/moonstat/api.html", "https://mooncakes.io/docs/moonbitstack/moonstat"):
        check(url in head, f"README.md: missing top entry {url}")
    check("docs/assets/logo.svg" in head, "README.md: logo not placed at the top")
    check(text.find("moonbitstack.github.io/moonstat/") < text.find("## Install"), "README.md: four entries must sit at the top")
    check("What's new" not in text and "CHANGELOG" not in text, "README.md: avoid release-note sections")


def check_repo_wiring():
    check((ROOT / ".moonignore").exists() and "src/examples/" in read(ROOT / ".moonignore"), ".moonignore must exclude src/examples/")
    gitignore = read(ROOT / ".gitignore")
    check("docs/engine/" in gitignore, ".gitignore must ignore docs/engine/")
    browser = ROOT / "src" / "examples" / "browser"
    check((browser / "moon.pkg").exists() and (browser / "main.mbt").exists(), "src/examples/browser package missing")
    main_mbt = read(browser / "main.mbt")
    check('pkgtype(kind: "foreign_library")' in read(browser / "moon.pkg"), "browser example must be a foreign_library package")
    check("#export_name(\"moonstat_analyze\")" in main_mbt and "#export_name(\"moonstat_dist_curve\")" in main_mbt, "browser exports missing")
    core = "\n".join(read(p) for p in (ROOT / "src").rglob("*.mbt") if "examples" not in p.parts)
    check("moonstat_analyze" not in core, "browser glue must not leak into the library")
    workflow = read(ROOT / ".github" / "workflows" / "docs.yml") if (ROOT / ".github" / "workflows" / "docs.yml").exists() else ""
    check(bool(workflow), ".github/workflows/docs.yml missing")
    for token in ("name: Docs", "ubuntu-26.04", "actions/configure-pages@v6", "actions/upload-pages-artifact@v5", "actions/deploy-pages@v5",
                  "scripts/gen_api.py", "scripts/check_snippets.py", "scripts/check_site.py", "src/examples/browser", "docs/engine/moonstat.js"):
        check(token in workflow, f"docs.yml: missing {token}")
    check("gh-pages" not in workflow, "docs.yml: must not push a gh-pages branch")
    check("git diff --exit-code" in workflow, "docs.yml: must verify generated docs are up to date")


def check_engine(path):
    if not path:
        return
    engine = Path(path)
    check(engine.exists(), f"compiled engine missing: {path}")
    if not engine.exists():
        return
    text = read(engine)
    check("moonstat_analyze" in text and "moonstat_dist_curve" in text, "compiled engine lacks expected exports")
    check("export" in text, "compiled engine is not an ES module")
    check(len(text) > 20000, "compiled engine looks too small to contain the library")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engine", default="")
    args = ap.parse_args()
    check_css()
    check_logo()
    for name in PAGES:
        check_common_page(name)
    check_assets_js()
    check_pages_content()
    check_api_completeness()
    check_generated_markers()
    check_readme()
    check_repo_wiring()
    check_engine(args.engine)
    if problems:
        print("site checks failed:")
        for item in problems:
            print(" - " + item)
        return 1
    print(f"site checks passed: {len(PAGES)} pages, {len(PACKAGES)} packages, API completeness verified")
    return 0


if __name__ == "__main__":
    sys.exit(main())
