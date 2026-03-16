import math
import random
import pymol
import __main__
from tqdm import trange
import imageio.v2 as imageio
import Bio.PDB
from Bio.PDB.MMCIFParser import MMCIFParser
import os
from multiprocessing import Process
import tkinter.filedialog
import datetime
from pathlib import Path

TimeFormat = "%Y%m%d-%H%M%S"


def get_time():
    return datetime.datetime.now().strftime(TimeFormat)


def get_b_factor_lims(pdb_fn: str) -> tuple[int, int]:
    if pdb_fn.endswith('.pdb'):
        parser = Bio.PDB.PDBParser(PERMISSIVE=1)
    elif pdb_fn.endswith('.cif'):
        parser = MMCIFParser()
    else:
        assert False
    structure = parser.get_structure('temp', pdb_fn)
    max_b_factor, min_b_factor = -math.inf, math.inf
    for atom in structure.get_atoms():
        b = atom.get_bfactor()
        max_b_factor = max(max_b_factor, b)
        min_b_factor = min(min_b_factor, b)

    return min_b_factor, max_b_factor


def real_pdb2gif(
        period: int = 3, draw_color: bool = False, show_mode: str = 'cartoon'
) -> None:
    """

    :param show_mode:
    :param draw_color:
    :param period: The duration of the gif in seconds.
    :return:
    """
    pdb_fn = tkinter.filedialog.askopenfilename(
        filetypes=[("PDB files", "*.pdb"), ("CIF files", "*.cif")],
        title="Choose an input PDB file",
    )
    assert pdb_fn.endswith(".pdb") or pdb_fn.endswith(".cif")
    print("Loading file '%s'" % pdb_fn)

    __main__.pymol_argv = ['pymol', '-qc']
    pymol.finish_launching()
    pymol.cmd.load(pdb_fn, 'temp')

    if draw_color:
        b_factor_lims = get_b_factor_lims(pdb_fn)
        print("Range of b_factor:", b_factor_lims)
        l, r = b_factor_lims  # 1, 5
        assert l <= r, "l = %f, r = %f" % (l, r)
        margin = (r - l) * 0.05
        l, r = l + margin, r - margin
        palette_colors = ['red', 'yellow', 'green', 'cyan', 'blue', ]  # 'purple']  # [::-1]  'red',
        pymol.cmd.spectrum(
            "b",
            palette="_".join(palette_colors),
            # palette="purple_blue_cyan_green_yellow_red",
            minimum=l, maximum=r,
        )
    # pymol.cmd.hide('all')
    # pymol.cmd.show(show_mode)
    pymol.cmd.remove('solvent')
    pymol.cmd.set("opaque_background", "on")
    pymol.cmd.rotate('x', random.randint(-180, 180))
    axis = 'y'
    temp_fns = []
    frames = []
    k = 3
    for angle in trange(
            0, 360, k, desc="Generating gif for '%s'" % pdb_fn,
    ):
        pymol.cmd.rotate(axis, k)
        temp_fn = "_pymol_temp_%d.png" % angle
        temp_fns.append(temp_fn)
        pymol.cmd.png(temp_fn, dpi=256)
        # exit(0)
        frames.append(imageio.imread(temp_fn))
        os.remove(temp_fn)

    print("Save as file in dialogue")
    ofn = "%s_%s.gif" % (os.path.basename(pdb_fn)[:-4], get_time())
    ofn = tkinter.filedialog.asksaveasfilename(
        initialdir=Path(pdb_fn).parent,
        initialfile=ofn,
        filetypes=[("GIF files", "*.gif"), ]
    )
    assert ofn.endswith(".gif")
    print("Saving file '%s' ..." % ofn)
    imageio.mimsave(ofn, frames, format="GIF", duration=period / 360)
    pymol.cmd.quit()


def pdb2gif() -> None:
    proc = Process(
        target=real_pdb2gif,
        args=(),
    )
    proc.start()
    proc.join()


if __name__ == '__main__':
    pdb2gif()
