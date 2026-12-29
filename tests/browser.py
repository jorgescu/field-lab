import json, os, sys, tempfile
from pathlib import Path
from playwright.sync_api import sync_playwright

def exercise(page,lab,w):
    errors=[]
    page.on("pageerror",lambda e:errors.append(str(e)))
    page.on("console",lambda e: errors.append(e.text) if e.type=='error' else None)
    page.set_default_timeout(3500)
    page.goto(Path('dist',lab,'index.html').resolve().as_uri())
    assert not errors,errors
    loc=page.locator
    def click(id):loc(id).click()
    def choose(id,k):
        if id=='chain' and w<=700:
            loc('#lens').select_option(str(k))
            return
        click(f'#{id} button[data-id="{k}"]')
    def fits():
        assert page.evaluate('document.documentElement.scrollWidth<=innerWidth'),(w,lab)
    def export(id):
        with page.expect_download() as ev:click('#'+id)
        return json.loads(Path(ev.value.path()).read_text())
    def snap(sub=''):
        if os.getenv('SHOTS') and w in (390,1366):
            page.evaluate("window.scrollTo(0,0)")
            page.screenshot(path=f"{os.environ['SHOTS']}/{lab}{sub}-{w}.png")
    fits()
    page.keyboard.press('Tab')
    assert page.evaluate("document.activeElement.className")=='skip'
    page.keyboard.press('Enter')
    page.evaluate('document.activeElement.blur()')
    snap()
    if lab=='field-lab':
        assert loc('#iter').inner_text()
        start=loc('#iter').inner_text()
        click('#step')
        assert loc('#iter').inner_text()!=start
        click('#play')
        page.wait_for_timeout(240)
        click('#play')
        loc('#probe').press('Home')
        assert loc('#xp').inner_text()=='0 m'
        click('#heat')
        assert float(loc('#xp').inner_text().split()[0])>0
        click('#coarse')
        assert 'Outside' in loc('#report').inner_text()
        assert len(export('save')['observation']['profile']['E'])==201
        click('#spectrum')
        assert loc('#response tbody tr').count()==9
        loc('#vS').fill('1.1')
        click('#params .primary')
        assert 'CFL' in loc('#error').inner_text()
        for i in (0,2,3,4):
            choose('tabs',i);fits()
            if i==0:
                loc('#vsigma').fill('0.005')
                click('#params .primary')
                assert 'Skin depth' in loc('#report').inner_text()
                import hashlib
                result=export('save')
                js=loc('script:not([type])').text_content().encode('utf-8')
                assert result['code']=='sha256:'+hashlib.sha256(js).hexdigest()
                assert result['source']['baseRevision']=='829beb382162ce9f8610428727e77ab8d2ceba63'
                assert result['source']['historicalRevision']==json.loads(loc('#archive').text_content())['schneider']['execution']['commit']
                assert result['source']['status']=='standalone build'
                assert 'Historical lossless solver only' in loc('#report').inner_text()
                assert 'not applicable' in loc('#report').inner_text()
                assert 'Conductive medium' in loc('#compare').inner_text()
                fits()
                loc('#vsigma').fill('0.05')
                click('#params .primary')
                assert 'translating packet' in loc('#error').inner_text()
                loc('#vsigma').fill('0')
                click('#params .primary')
            if i!=4:assert 'Pass' in loc('#view').inner_text()
            if i==3:assert export('save')['observation']['passed']
        snap('-meep')
        choose('res',0)
        loc('#X').press('End')
        assert '[19,' in loc('#cell').inner_text()
    else:
        assert 'Outside' in loc('#conclusion').inner_text()
        choose('chain',0)
        click('.dependencies [data-id="12"]')
        assert 'control' in loc('#content').inner_text()
        click('#back')
        click('.dependencies [data-id="10"]')
        choose('cases',0)
        assert 'Outside' not in loc('#conclusion').inner_text()
        for i in range(7):
            choose('chain',i);fits()
        assert 'Outside' in loc('#new').inner_text()
        choose('tabs',1)
        snap('-chronos')
        choose('chain',6)
        assert '0 → 1' in loc('#new').inner_text()
        loc('#lock').select_option(label='Shared lock')
        click('#variant button')
        assert 'outside assumptions' in loc('#new').inner_text()
        assert export('exp')['input']['parameters']['tasks'][0]['lock']
        choose('tabs',2);choose('confidence',1);fits()
        choose('tabs',3);fits()
        choose('tabs',4)
        click('#tpl0');click('#test')
        assert 'INSUFFICIENT' in loc('#msg').inner_text()
        loc('#upload').set_input_files('studies/liu/model_spec.yaml')
        click('#test')
        assert '7 local template runs' in loc('#msg').inner_text()
        data=json.loads(loc('#draft').input_value())
        data['source']['title']='<img src=x onerror=alert()>'
        data['model_spec']['units']['cost']='years'
        loc('#draft').fill(json.dumps(data));click('#test')
        assert 'units' in loc('#msg').inner_text() and loc('img').count()==0
        fits()
    assert not errors, errors

with sync_playwright() as p:
    b=p.chromium.launch(executable_path=os.getenv('CHROMIUM'),headless=True)
    print('Chromium',b.version)
    for lab in sys.argv[1:] or ['field-lab','paper-lab']:
        for w in [int(x) for x in os.getenv('WIDTHS','1366,768,390,320').split(',')]:
            page=b.new_page(viewport={'width':w,'height':976 if w>650 else 844},reduced_motion='reduce',offline=True)
            exercise(page,lab,w)
            print(lab,w,'OK')
            page.close()
    b.close()
