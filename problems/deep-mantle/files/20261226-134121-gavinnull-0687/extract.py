"""Extract raster images from the KDR17 PDFs: Suppl. Fig. 4 (p.4) and 5 (p.5) maps -> img_<page>_<xref>.npy,
main-text Fig. 2 composite (p.3, 1672x2528) -> fig2.npy.  Reads image data only; executes nothing from the PDFs."""
import numpy as np
import fitz


def rgb(doc, xref):
    pix = fitz.Pixmap(doc, xref)
    if pix.colorspace is None or pix.colorspace.n != 3:
        pix = fitz.Pixmap(fitz.csRGB, pix)
    return np.frombuffer(pix.samples, np.uint8).reshape(pix.h, pix.w, pix.n)[:, :, :3].copy()


d = fitz.open('data/kdr17sup.pdf')
for pg in (4, 5):
    for im in d[pg - 1].get_images(full=True):
        if (im[2], im[3]) == (361, 181):
            np.save(f'img_{pg}_{im[0]}.npy', rgb(d, im[0]))
m = fitz.open('data/kdr17.pdf')
big = [im for im in m[2].get_images(full=True) if (im[2], im[3]) == (1672, 2528)][0]
np.save('fig2.npy', rgb(m, big[0]))
print('ok')
