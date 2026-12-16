"""The report as a page: errors, warnings and overhangs by layer.

Errors and warnings: every layer where Bambu Studio would leave something of
the part out (errors) or drop something harmless (warnings), with what is
wrong and where, and a picture of the layer (the outline Bambu slices, the
wall it prints, the problem outlined, circled and numbered). Overhangs: walls
printed over nothing, which can be ticked and held with support ribs (the
picks go back to the add-in when the page is shown in Fusion).

One self-contained HTML file (inline SVG and a few lines of script), shown in
Fusion's HTML palette after a run and saved next to the text report, so it
also opens in any browser and can be shared.
"""
import html
import json

BG = '#ffffff'
PATH = '#222222'
BELOW = '#b4b4b4'
OUTLINE = '#9a9a9a'
RED = '#dc2626'
REGION = 'rgba(220, 38, 38, 0.28)'
HILITE = 'rgba(220, 38, 38, 0.35)'
CLOSE_UP_MAX = 10.0     # mm: half the width of a finding's close-up at most
LOOP_COLORS = ('#222222', '#2563eb', '#9333ea', '#ea580c', '#059669', '#db2777', '#0891b2')

def _d(polyline):
    """SVG path data in mm, y flipped (SVG y runs down)."""
    first, rest = polyline[0], polyline[1:]
    return f'M{first[0]:.3f},{-first[1]:.3f}' + ''.join(f'L{x:.3f},{-y:.3f}' for x, y in rest)


def _bbox(polylines):
    xs = [x for p in polylines for x, _ in p]
    ys = [y for p in polylines for _, y in p]
    return (min(xs), min(ys), max(xs), max(ys)) if xs else (-1.0, -1.0, 1.0, 1.0)


def _grow(box, margin):
    return box[0] - margin, box[1] - margin, box[2] + margin, box[3] + margin


def _group(gid, view):
    """The drawing of one layer, defined once and used by its pictures.

    Overhang views ('path', 'below', 'red', 'region') and layer views
    ('outline', 'loops': one list of polylines per wall loop)."""
    parts = [f'<g id="{gid}">']
    if view.get('region'):
        parts.append(f'<path d="{"".join(_d(p) for p in view["region"])}" fill="{REGION}" '
                     'fill-rule="evenodd" stroke="none"/>')
    for p in view.get('hilite', ()):
        if len(p) > 1:
            parts.append(f'<path d="{_d(p)}" class="hilite"/>')
    for p in view.get('outline', ()):
        parts.append(f'<path d="{_d(p)}" class="outline"/>')
    for p in view.get('below', ()):
        parts.append(f'<path d="{_d(p)}" class="below"/>')
    for p in view.get('path', ()):
        parts.append(f'<path d="{_d(p)}" class="path"/>')
    for k, p in enumerate(view.get('loops', ())):
        parts.append(f'<path d="{_d(p)}" class="loop" stroke="{LOOP_COLORS[k % len(LOOP_COLORS)]}"/>')
    for p in view.get('red', ()):
        parts.append(f'<path d="{_d(p)}" class="red"/>')
    parts.append('</g>')
    return ''.join(parts)


def _lines(view):
    return list(view.get('path', ())) + list(view.get('below', ())) + list(view.get('loops', ())) \
        + list(view.get('outline', ()))


def _picture(gid, box, marks, mark_r, title, numbered=False):
    x0, y0, x1, y1 = box
    w, h = x1 - x0, y1 - y0
    circles = ''.join(f'<circle cx="{m[0]:.3f}" cy="{-m[1]:.3f}" r="{mark_r:.3f}" class="mark"/>' for m in marks)
    if numbered:
        circles += ''.join(f'<text x="{m[0] + 1.1 * mark_r:.3f}" y="{-m[1] - 1.1 * mark_r:.3f}" '
                           f'font-size="{1.6 * mark_r:.3f}" class="num">{k + 1}</text>' for k, m in enumerate(marks))
    return (f'<figure><figcaption>{html.escape(title)}</figcaption>'
            f'<svg viewBox="{x0:.3f} {-y1:.3f} {w:.3f} {h:.3f}" preserveAspectRatio="xMidYMid meet">'
            f'<rect x="{x0:.3f}" y="{-y1:.3f}" width="{w:.3f}" height="{h:.3f}" fill="{BG}"/>'
            f'<use href="#{gid}"/>{circles}</svg></figure>')


def _layers(a, b):
    return f'Layer {a + 1}' if a == b else f'Layers {a + 1}–{b + 1}'


def _heights(stack, a, b):
    return f'z {stack.bands[a][0]:.2f}–{stack.bands[b][1]:.2f} mm'


# ----- entries ------------------------------------------------------------------

def layer_entries(ranges, views, stack, reason_text, findings, to_world=None, minor=False):
    """Entries for errors (minor False) or warnings (minor True): ranges
    [(first, last, [kinds])]; views {layer: bambu_check view}; findings
    {layer: [findings, each with 'z']}. The picture is of the first layer of
    the range with such findings."""
    out = []
    for a, b, kinds in ranges:
        li = next((k for k in range(a, b + 1) if any(f['minor'] == minor for f in findings.get(k, ()))), a)
        items = []
        for f in findings.get(li, ()):
            if f['minor'] != minor:
                continue
            x, y = f['at']
            pos = to_world(x, y, f['z']) if to_world is not None else (x, y, f['z'])
            items.append({'title': f['title'], 'cause': f['cause'], 'at': f['at'], 'size': f['size'],
                          'position': pos})
        e = {'label': _layers(a, b), 'sub': _heights(stack, a, b), 'layer': li,
             'reasons': [reason_text.get(k, k) for k in kinds],
             'short': items[0]['title'] if items else ', '.join(reason_text.get(k, k) for k in kinds),
             'findings': items, 'where': 'world' if to_world is not None else 'local', 'view': views.get(li)}
        e['points'] = [f['at'] for f in items]
        if items:
            e['point'], e['longest'] = items[0]['at'], items[0]['size']
        out.append(e)
    return out


def overhang_entries(ranges, views, stack, to_world=None, limit=60, bridge=5.0):
    """Entries for overhangs from report.overhang_ranges() and
    OverhangTracker.views. Ranges over the same layers, of the same kind and
    on the same side of `bridge` (e.g. several spots on one layer) share one
    entry with a mark at each spot; the picture shows the layer with the
    longest unsupported stretch and the close-up centres on it. Entries
    longer than `bridge` mm come first ('long'). At most `limit` entries.
    to_world: (x, y, z) local mm -> world mm. Returns (entries, ranges covered)."""
    merged = {}
    for a, b, kind, longest, pt, li, *rest in sorted(ranges, key=lambda r: r[3] <= bridge):
        key = (a, b, kind, longest > bridge)
        if key not in merged:
            if len(merged) >= limit:
                continue
            merged[key] = {'longest': longest, 'point': pt, 'layer': li, 'points': [], 'count': 0, 'members': []}
        m = merged[key]
        m['points'].append(pt)
        m['members'] += rest[0] if rest else []
        m['count'] += 1
        if longest > m['longest']:
            m['longest'], m['point'], m['layer'] = longest, pt, li
    out = []
    for (a, b, kind, long), m in merged.items():
        li, pt = m['layer'], m['point']
        z = 0.5 * (stack.bands[li][0] + stack.bands[li][1])
        pos = to_world(pt[0], pt[1], z) if to_world is not None else (pt[0], pt[1], z)
        out.append({'label': _layers(a, b), 'sub': _heights(stack, a, b), 'kind': kind, 'long': long,
                    'longest': m['longest'], 'layer': li, 'z': z, 'point': pt, 'points': m['points'],
                    'spots': m['count'], 'position': pos, 'where': 'world' if to_world is not None else 'local',
                    'members': m['members'], 'view': views.get(li)})
    return out, sum(m['count'] for m in merged.values())


# ----- page ---------------------------------------------------------------------

def _pictures(gid, e, line_width, close_up):
    view = e['view']
    lines = _lines(view)
    whole = _bbox(lines)
    span = max(whole[2] - whole[0], whole[3] - whole[1], 1.0)
    whole = _grow(whole, 0.03 * span)
    numbered = bool(e.get('findings'))
    pics = [_picture(gid, whole, e.get('points', ()), 0.035 * span, f'Layer {e["layer"] + 1}, whole', numbered)]
    if close_up:
        half = max(4.0, 1.2 * e['longest'], 6.0 * line_width)
        if numbered:
            half = min(half, CLOSE_UP_MAX)       # a long piece: where it is cut off matters, not all of it
        px, py = e['point']
        what = 'finding 1' if numbered else 'the longest'
        pics.append(_picture(gid, (px - half, py - half, px + half, py + half), [e['point']], 0.06 * half,
                             f'Close-up of {what} ({2 * half:.0f} mm across)', numbered))
    return '<div class="pics">' + ''.join(pics) + '</div>'


def page(title, errors, warnings, overhangs, line_width, overhang_deg, overhang_total=None, bridge=5.0):
    """The page: tabs for errors, warnings and overhangs (lists of entries
    from layer_entries / overhang_entries; overhangs longer than `bridge` mm
    are listed first, apart from the short ones)."""
    n_long = sum(1 for e in overhangs if e.get('long'))
    groups = {0: f'Longer than {bridge:g} mm ({n_long})',
              n_long: f'Up to {bridge:g} mm, short: usually bridge fine ({len(overhangs) - n_long})'}
    covered = sum(e['spots'] for e in overhangs)
    total = covered if overhang_total is None else overhang_total
    defs, tabs = [], []
    targets = {}          # entry -> what the add-in needs to support it (supports.SupportPlanner)
    n = 0
    for tab, entries in (('errors', errors), ('warnings', warnings), ('overhangs', overhangs)):
        items, sections = [], []
        for k, e in enumerate(entries):
            if tab == 'overhangs' and k in groups:
                items.append(f'<li class="group">{html.escape(groups[k])}</li>')
            i = n
            n += 1
            gid = f'L{i}'
            if tab == 'overhangs':
                cls = 'outer' if e['kind'] in ('outer surface', 'pattern cut') else 'internal'
                spots = f' · {e["spots"]} spots' if e['spots'] > 1 else ''
                short = f'{e["kind"]} · {e["longest"]:.1f} mm{spots}'
                pos = e['position']
                at = f' at {e["spots"]} spots (circled)' if e['spots'] > 1 else ''
                body = (f'<p><b>{html.escape(e["kind"].capitalize())}</b> overhang{at}: up to {e["longest"]:.1f} mm '
                        f'of wall printed over nothing. Vase mode prints only the wall, so a wall is held up only '
                        f'by the wall of the layer below. Longest at ({pos[0]:.1f}, {pos[1]:.1f}, {pos[2]:.1f}) mm '
                        f'{e["where"]}.</p>'
                        f'<p class="legend"><i style="background:{PATH}"></i>toolpath of this layer'
                        f'<i style="background:{BELOW}"></i>layer below<i style="background:{RED}"></i>'
                        'printed over nothing</p>')
            else:
                cls = tab
                short = e['short']
                found = ''.join(
                    f'<li><b>{html.escape(f["title"])}</b>, at ({f["position"][0] + 0.0:.1f}, '
                    f'{f["position"][1] + 0.0:.1f}, {f["position"][2] + 0.0:.1f}) mm {e["where"]} (circled, number '
                    f'{k + 1})<br><span>{html.escape(f["cause"])}</span></li>' for k, f in enumerate(e['findings']))
                body = (f'<h3>What Bambu Studio would do here (layer {e["layer"] + 1})</h3>'
                        f'<ol class="findings">{found}</ol>' if found else
                        '<p class="note" style="padding:0">No single spot located on this layer: '
                        + html.escape('; '.join(e['reasons'])) + '</p>')
                body += (f'<p class="legend"><i style="background:{OUTLINE}"></i>outline Bambu slices'
                         f'<i style="background:{LOOP_COLORS[0]}"></i>wall it prints (a split wall: each piece in '
                         f'its own colour)<i style="background:{RED}"></i>what is left out (circled)</p>')
            view = e['view']
            if view is None or not _lines(view):
                pics = '<p class="note">No picture kept for this layer.</p>'
            else:
                defs.append(_group(gid, view))
                pics = _pictures(gid, e, line_width, tab == 'overhangs' or e.get('point') is not None)
            pick = ''
            # any kind: a recess in the outer surface growing going up has the
            # part below it too (only spots with air below cannot be held)
            if tab == 'overhangs' and e.get('members'):
                targets[i] = {'kind': e['kind'], 'members': [[li, round(p[0], 3), round(p[1], 3)]
                                                             for li, p in e['members']]}
                pick = f'<input type="checkbox" class="pick" data-i="{i}" title="Support this overhang">'
            items.append(f'<li class="row">{pick}<button data-i="{i}" class="{cls}"><b>{html.escape(e["label"])}</b>'
                         f'<span>{html.escape(e["sub"])}</span><span>{html.escape(short)}</span></button></li>')
            sections.append(f'<section data-i="{i}"><h2>{html.escape(e["label"])} '
                            f'<small>{html.escape(e["sub"])}</small></h2>{body}{pics}</section>')
        tabs.append((tab, items, sections))

    counts = {'errors': len(errors), 'warnings': len(warnings),
              'overhangs': covered if covered == total else f'{covered} of {total}'}
    labels = {'errors': 'Errors', 'warnings': 'Warnings', 'overhangs': 'Overhangs'}
    tab_buttons = ''.join(f'<button class="tab" data-tab="{t}">{labels[t]} <span>{counts[t]}</span></button>'
                          for t, _, _ in tabs)
    lists = ''.join(f'<ul data-tab="{t}">' + (''.join(items) or '<li class="none">None.</li>') + '</ul>'
                    for t, items, _ in tabs)
    more = (f'<p class="note" data-tab="overhangs">{total - covered} more overhang range(s) are only in the '
            'text report.</p>' if total > covered else '')
    bar = ('<div class="bar" data-tab="overhangs"><button id="support" disabled>Support selected</button>'
           '<p id="support-msg">Tick overhangs to hold them with support cuts: ribs grown in below them at the '
           'overhang limit, so no stretch of their wall is printed over nothing for more than 5 mm.</p></div>'
           if targets else '')
    sections = ''.join(s for _, _, ss in tabs for s in ss)
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(title)}</title>
<style>
:root {{ color-scheme: light; --line: #d9d9d9; --muted: #666; --sel: #eef2ff; }}
* {{ box-sizing: border-box; }}
body {{ margin: 0; font: 13px/1.4 system-ui, -apple-system, "Segoe UI", sans-serif; color: #222; background: #fafafa;
        display: flex; height: 100vh; }}
nav {{ width: 290px; flex: none; display: flex; flex-direction: column; border-right: 1px solid var(--line);
       background: #fff; }}
nav header {{ padding: 12px 14px 8px; }}
nav h1 {{ font-size: 15px; margin: 0; }}
.tabs {{ display: flex; border-bottom: 1px solid var(--line); }}
.tab {{ flex: 1; border: 0; background: none; padding: 8px 4px; font: inherit; cursor: pointer; color: var(--muted);
        border-bottom: 2px solid transparent; }}
.tab span {{ display: inline-block; min-width: 18px; padding: 0 5px; border-radius: 9px; background: #eee;
             font-size: 11px; }}
.tab[aria-selected="true"] {{ color: #222; border-bottom-color: #222; font-weight: 600; }}
.lists {{ overflow-y: auto; flex: 1; }}
nav ul {{ list-style: none; margin: 0; padding: 0; display: none; }}
nav ul.on {{ display: block; }}
nav li.none {{ padding: 10px 14px; color: var(--muted); }}
nav li.row {{ display: flex; align-items: stretch; }} nav li.row button {{ flex: 1; }}
nav li.row .pick {{ margin: 0 0 0 10px; align-self: center; }}
.bar {{ padding: 8px 14px; border-bottom: 1px solid var(--line); }}
.bar button {{ font: inherit; padding: 5px 10px; border: 1px solid #222; border-radius: 4px; background: #222;
               color: #fff; cursor: pointer; }}
.bar button:disabled {{ background: #eee; color: #999; border-color: #ddd; cursor: default; }}
.bar p {{ margin: 6px 0 0; color: var(--muted); font-size: 12px; }}
nav li.group {{ padding: 8px 14px 4px; color: var(--muted); font-size: 11px; font-weight: 600; text-transform: uppercase;
               letter-spacing: 0.03em; background: #f5f5f5; border-bottom: 1px solid var(--line); }}
nav ul button {{ display: block; width: 100%; text-align: left; border: 0; border-bottom: 1px solid var(--line);
                 background: none; padding: 7px 14px; cursor: pointer; font: inherit; color: inherit; }}
nav ul button span {{ display: block; color: var(--muted); font-size: 12px; }}
nav ul button b::before {{ content: "● "; }}
.errors b::before {{ color: {RED}; }} .warnings b::before {{ color: #f59e0b; }}
.internal b::before {{ color: {RED}; }} .outer b::before {{ color: #f59e0b; }}
nav ul button[aria-current="true"] {{ background: var(--sel); }}
main {{ flex: 1; overflow-y: auto; padding: 14px 18px; }}
main h2 {{ font-size: 16px; margin: 0 0 6px; }} main h2 small {{ color: var(--muted); font-weight: normal; }}
section {{ display: none; }} section.on {{ display: block; }}
.reasons {{ margin: 0 0 8px; padding-left: 18px; }} .reasons li {{ margin-bottom: 6px; }}
.reasons span {{ color: var(--muted); }}
.legend {{ color: var(--muted); font-size: 12px; margin: 0 0 10px; }}
.legend i {{ display: inline-block; width: 18px; height: 3px; vertical-align: middle; margin: 0 4px 0 10px; }}
.pics {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(320px, 1fr)); gap: 12px; }}
figure {{ margin: 0; background: #fff; border: 1px solid var(--line); border-radius: 6px; padding: 6px; }}
figcaption {{ color: var(--muted); font-size: 12px; margin-bottom: 4px; }}
svg {{ width: 100%; height: 420px; display: block; }}
.path {{ fill: none; stroke: {PATH}; stroke-width: 1.2px; vector-effect: non-scaling-stroke; stroke-linejoin: round; }}
.below {{ fill: none; stroke: {BELOW}; stroke-width: 1.2px; vector-effect: non-scaling-stroke; }}
.outline {{ fill: none; stroke: {OUTLINE}; stroke-width: 1px; vector-effect: non-scaling-stroke; }}
.loop {{ fill: none; stroke-width: 1.6px; vector-effect: non-scaling-stroke; stroke-linejoin: round; }}
.red {{ fill: none; stroke: {RED}; stroke-width: 3.5px; vector-effect: non-scaling-stroke; stroke-linecap: round; }}
.num {{ fill: {RED}; font-weight: 700; font-family: system-ui, sans-serif; }}
.hilite {{ fill: {HILITE}; stroke: {RED}; stroke-width: 2.5px; vector-effect: non-scaling-stroke; stroke-linejoin: round; }}
main h3 {{ font-size: 13px; margin: 12px 0 4px; }}
.findings {{ margin: 0 0 8px; padding-left: 20px; }} .findings li {{ margin-bottom: 6px; }}
.findings span {{ color: var(--muted); }} .findings li.minor b {{ font-weight: 500; color: #555; }}
.mark {{ fill: none; stroke: {RED}; stroke-width: 2px; vector-effect: non-scaling-stroke; }}
.note {{ color: var(--muted); padding: 0 14px; }}
@media (max-width: 700px) {{ body {{ flex-direction: column; height: auto; }} nav {{ width: auto; max-height: 45vh; }} }}
</style></head>
<body>
<nav><header><h1>{html.escape(title)}</h1></header>
<div class="tabs">{tab_buttons}</div>
{bar}<div class="lists">{lists}{more}</div></nav>
<main>
<p class="note" id="empty" style="padding:0">Nothing to show in this tab.</p>
{sections}
<svg width="0" height="0" style="position:absolute"><defs>{''.join(defs)}</defs></svg>
</main>
<script>
const TARGETS = {json.dumps(targets, separators=(',', ':'))};
const tabs = [...document.querySelectorAll('.tab')];
const lists = [...document.querySelectorAll('nav ul')];
const sections = [...document.querySelectorAll('section')];
let current = null;
function showItem(i) {{
  document.querySelectorAll('nav ul button').forEach(b => b.setAttribute('aria-current', b.dataset.i == i));
  sections.forEach(s => s.classList.toggle('on', s.dataset.i == i));
  document.getElementById('empty').style.display = i == null ? 'block' : 'none';
}}
function showTab(t) {{
  current = t;
  tabs.forEach(b => b.setAttribute('aria-selected', b.dataset.tab == t));
  lists.forEach(l => l.classList.toggle('on', l.dataset.tab == t));
  document.querySelectorAll('.note[data-tab], .bar[data-tab]').forEach(n => n.style.display = n.dataset.tab == t ? '' : 'none');
  const first = document.querySelector(`nav ul[data-tab="${{t}}"] button`);
  showItem(first ? first.dataset.i : null);
}}
tabs.forEach(b => b.addEventListener('click', () => showTab(b.dataset.tab)));
// support cuts: the picked overhangs go to the add-in (only inside Fusion)
const supportBtn = document.getElementById('support');
const supportMsg = document.getElementById('support-msg');
// Fusion adds `adsk` to its palettes after the page has loaded: look for it on click
function inFusion() {{ return typeof adsk !== 'undefined' && adsk && typeof adsk.fusionSendData === 'function'; }}
function picked() {{ return [...document.querySelectorAll('.pick:checked')].map(c => TARGETS[c.dataset.i]); }}
document.querySelectorAll('.pick').forEach(c => c.addEventListener('change', () => {{
  const n = picked().length;
  supportBtn.textContent = n ? `Support selected (${{n}})` : 'Support selected';
  supportBtn.disabled = !n;
}}));
if (supportBtn) supportBtn.addEventListener('click', () => {{
  const targets = picked();
  if (!targets.length) return;
  if (!inFusion()) {{
    supportMsg.textContent = 'Not connected to Fusion: open this page from the Vase Contour report in Fusion '
      + '(it opens after a run) to add support cuts.';
    return;
  }}
  supportBtn.disabled = true;
  supportMsg.textContent = 'Cutting again with support cuts under ' + targets.length + ' overhang(s); see Fusion.';
  adsk.fusionSendData('support', JSON.stringify({{targets}}));
}});
document.querySelectorAll('nav ul button').forEach(b => b.addEventListener('click', () => showItem(b.dataset.i)));
document.addEventListener('keydown', e => {{
  const bs = [...document.querySelectorAll(`nav ul[data-tab="${{current}}"] button`)];
  const cur = bs.findIndex(b => b.getAttribute('aria-current') === 'true');
  if (e.key === 'ArrowDown' && cur < bs.length - 1) showItem(bs[cur + 1].dataset.i);
  if (e.key === 'ArrowUp' && cur > 0) showItem(bs[cur - 1].dataset.i);
}});
showTab({'"errors"' if errors else ('"warnings"' if warnings else '"overhangs"')});
</script>
</body></html>
'''


def write(path, title, errors, warnings, overhangs, line_width, overhang_deg, overhang_total=None, bridge=5.0):
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(page(title, errors, warnings, overhangs, line_width, overhang_deg, overhang_total, bridge))
