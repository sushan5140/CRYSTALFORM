"""Optional real Chromium test. Run with python -m tests.browser."""
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import os
from playwright.sync_api import sync_playwright
from crystalform import verify

artifacts = Path(os.environ.get("BROWSER_ARTIFACTS", "browser-artifacts"))
artifacts.mkdir(exist_ok=True, parents=True)

with sync_playwright() as playwright, TemporaryDirectory() as tmp:
    browser = playwright.chromium.launch()
    for w in [360, 768, 1440]:
        page = browser.new_page(viewport={"width":w,"height":900})
        errors = []
        page.on("pageerror",lambda e:errors.append(str(e)))
        page.goto(Path("index.html").resolve().as_uri())
        assert page.evaluate("document.documentElement.scrollWidth<=innerWidth")
        assert page.inner_text("#verdict") == "Exact match"
        page.screenshot(path=artifacts/f"explorer-{w}.png", full_page=True)
        page.locator("#shift").press("ArrowLeft")
        assert page.is_disabled("#export")
        page.click("#sticks")
        assert page.is_hidden("#widthControl")
        page.click("#reset")
        with page.expect_download() as saved:
            page.click("#export")
        target = Path(tmp)/"witness.json"
        saved.value.save_as(target)
        assert verify(json.loads(target.read_text())) == [[str(i),"1/4"] for i in range(4)]
        page.get_by_text("25 ppq",exact=True).click()
        assert page.inner_text("#countResult") == "16 bins"
        assert not errors,errors
        print(f"PASS Chromium viewport {w}×900: layout, keyboard, controls, exact download replay, reading preset", flush=True)
        page.close()
    browser.close()
print("PASS Chromium, 3 widths, exports, controls")
