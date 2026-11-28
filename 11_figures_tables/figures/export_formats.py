"""Run a figure script and save PNG (300 dpi), TIFF (600 dpi, LZW, RGB) and EPS (vector).

Usage: python3 export_formats.py FIGURE_SCRIPT NAME OUTDIR [script arguments ...]
The figure script's first PNG save is intercepted; PNG output is pixel-identical to running the
script directly. EPS cannot store transparency, so semi-transparent artists are blended with white
before the EPS is written.
"""
import sys, runpy, matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['ps.fonttype'] = 42
matplotlib.rcParams['pdf.fonttype'] = 42
import matplotlib.figure as mf
orig = mf.Figure.savefig
script, name, outdir = sys.argv[1], sys.argv[2], sys.argv[3]
args = sys.argv[4:]
done = {'v': False}
def patched(self, fname, *a, **k):
    fname = str(fname)
    if fname.endswith('.png') and not done['v']:
        done['v'] = True
        base = outdir + '/' + name
        orig(self, base + '.png', *a, **k)
        k2 = dict(k); k2['dpi'] = 600
        orig(self, base + '.tif', *a, pil_kwargs={'compression': 'tiff_lzw'}, **k2)
        from PIL import Image
        im = Image.open(base + '.tif'); dpi = im.info.get('dpi', (600, 600))
        if im.mode == 'RGBA':
            bg = Image.new('RGB', im.size, 'white'); bg.paste(im, mask=im.split()[3])
            bg.save(base + '.tif', compression='tiff_lzw', dpi=dpi)
        k3 = {kk: v for kk, v in k.items() if kk != 'dpi'}
        flatten(self)
        orig(self, base + '.eps', *a, format='eps', **k3)
    return None
import matplotlib.colors as mc
def blend(c, al):
    r = mc.to_rgba(c); a2 = al * r[3]
    return tuple(a2 * r[i] + (1 - a2) for i in range(3)) + (1.0,)
def flatten(fig):
    from matplotlib.lines import Line2D
    from matplotlib.collections import Collection
    n = 0
    for art in fig.findobj():
        al = art.get_alpha() if hasattr(art, 'get_alpha') else None
        if al is None or al >= 1: continue
        if isinstance(art, Line2D):
            art.set_color(blend(art.get_color(), al)); art.set_alpha(None); n += 1
        elif isinstance(art, Collection):
            fc = [blend(c, al) for c in art.get_facecolors()]; ec = [blend(c, al) for c in art.get_edgecolors()]
            art.set_alpha(None); art.set_facecolors(fc); art.set_edgecolors(ec if len(ec) else 'none'); n += 1
mf.Figure.savefig = patched
sys.argv = [script] + args
runpy.run_path(script, run_name='__main__')
