""" Tiled example images of the cells of a variant, like make_variant_cell_images (workflow/rules/qc.smk),
but cropped straight from the nd2 files with the viewer's crop code, so stitching/<well>/raw_pt.tif
is not needed.

    python -m viewer.variant_images /path/to/run R275P E161K --num-cells 25 --radius 100

For each variant, <out-dir>/<variant>.tif is a (channels, rows, cols) image with a grid of
num-cells crops, radius x radius phenotype pixels each (radius is the side length, as in
make_variant_cell_images; iPSC cells are often over 100 px across, so ~200 shows whole cells).
Crops are centred on the centroid of the cell mask (--center cell), of its nucleus (--center nucleus,
needs the merged segmentation/<well>_grid/nuclei.csv), or on the bbox centre as make_variant_cell_images
does (--center bbox). With --fit, only cells whose whole mask fits in the crop are used; either way
inside_fraction in <variant>_cells.csv is the part of the cell mask inside its crop. Channels are every channel of every phenotype cycle (PT, P1, ...), in
order, as in raw_pt.tif reshaped by that rule; their names are written to <out-dir>/channels.txt.
<variant>_cells.csv lists the cells used and where each is in the grid.

With --single, each cell is written instead as one 2D single-channel TIFF per channel,
<out-dir>/<variant>/<well>_cell<id>_<channel>.tif, with the raw (uint16) values unscaled and the
pixel size (um, from the nd2 metadata) in the ImageJ calibration; also in pixel_size.txt.
--singleandseq also writes the sequencing cycles over the same area, <well>_cell<id>_seq<cycle>_<channel>.tif
for every cycle and sequencing_channels channel, in bases pixels (the phenotype crop box mapped through
the phenotype frame transform, stitching/<well>/phenotype_frame.json, when there is one). Their side is
radius * bases_scale / phenotype_scale; seq_box_* in <variant>_cells.csv is where they are in the bases images.

With --cell-ids, the cells given are used instead of a random sample, e.g. ones picked from a grid:
cell ids, well:id, or a CSV with a cell_id column (and optionally well), such as an edited
<variant>_cells.csv. Without variants on the command line, the cells' own variants are used.

Cells come from the merged whole-well tables segmentation/<well>_grid/cells.csv and
sequencing/<well>_grid/cells_reads.csv (joined on the cell id), as in make_variant_cell_images,
or the <well>_grid<N>/ tables those are linked from, if the links have not been made yet.
Their bbox_* are phenotype pixels of the well composite, the coordinates the viewer crops in.
The columns needed are cached once per well in <run_dir>/viewer_cache/.
"""

import os
import re
import sys
import math
import time
import difflib
import collections
import argparse

import numpy as np
import pandas as pd

from .imaging import RunImages, load_config, find_input_files
from .files import well_names
from .tables import mask_columns, decode_mask


BBOX_COLUMNS = ['bbox_x1', 'bbox_y1', 'bbox_x2', 'bbox_y2']


def merged_table_path(run_dir, config, step, well, table):
    """ <step>_dir/<well>_grid/<table>, the hard link the workflow makes (link_merged_grid*) when a rule
    asks for it, or else the merged table it links to, <well>_grid<N>/<table> """
    step_dir = os.path.join(run_dir, config.get(step + '_dir', step + '/'))
    path = os.path.join(step_dir, well + '_grid', table)
    if os.path.exists(path):
        return path
    grid_size = int(config.get(step + '_grid_size', 1))
    if step == 'segmentation':
        grid_size = int(config.get('segmentation_{}_grid_size'.format(os.path.splitext(table)[0]), grid_size))
    linked = os.path.join(step_dir, well if grid_size == 1 else '{}_grid{}'.format(well, grid_size), table)
    return linked if os.path.exists(linked) else path


def well_table(run_dir, config, well, column, cache_dir, cells_table='cells.csv', reads_table='cells_reads.csv'):
    """ cell id -> bbox_* and column of one well, from the merged _grid tables, cached as parquet """
    cells_path = merged_table_path(run_dir, config, 'segmentation', well, cells_table)
    reads_path = merged_table_path(run_dir, config, 'sequencing', well, reads_table)
    for path in (cells_path, reads_path):
        if not os.path.exists(path):
            raise FileNotFoundError(path)
    name = '{}_{}_{}_{}_masks.parquet'.format(well, os.path.splitext(cells_table)[0], os.path.splitext(reads_table)[0],
            re.sub(r'\W', '_', column))
    path = os.path.join(cache_dir, name)
    if os.path.exists(path) and os.path.getmtime(path) >= max(os.path.getmtime(cells_path), os.path.getmtime(reads_path)):
        return pd.read_parquet(path)

    start = time.time()
    cells = read_cells(cells_path)
    header = pd.read_csv(reads_path, nrows=0).columns
    if column not in header:
        raise ValueError('No column {} in {}'.format(column, reads_path))
    reads = pd.read_csv(reads_path, index_col=0, usecols=[header[0], column], dtype={column: str})
    # a cell can have several rows when its barcode matches several library entries (e.g. the
    # 12 nt barcode and an 11 nt truncation of it); keep one row if they agree, none if they don't
    reads = reads.rename_axis('cell_id').reset_index().drop_duplicates().set_index('cell_id')
    conflicting = reads.index.duplicated(keep=False)
    if conflicting.any():
        print('{}: dropping {} cells whose rows in {} have different {}'.format(well,
                len(set(reads.index[conflicting])), reads_table, column), flush=True)
        reads = reads[~conflicting]
    # inner join, as make_variant_cell_images does
    table = pd.concat([cells, reads], axis=1, join='inner')
    table.index.name = 'cell_id'
    os.makedirs(cache_dir, exist_ok=True)
    table.to_parquet(path + '.tmp')
    os.replace(path + '.tmp', path)
    print('cached {} cells of {} in {} ({:.0f}s)'.format(len(table), well, path, time.time() - start), flush=True)
    return table


def read_cells(path):
    """ cell id -> bbox_*, plus mask (the finest encoded mask column, renamed) and mask_scale if it has one """
    header = pd.read_csv(path, nrows=0).columns
    masks = mask_columns(header)
    usecols = [header[0]] + BBOX_COLUMNS + ([masks[0][1]] if masks else [])
    cells = pd.read_csv(path, index_col=0, usecols=usecols)
    if masks:
        cells = cells.rename(columns={masks[0][1]: 'mask'})
        cells['mask_scale'] = masks[0][0]
    return cells


def nuclei_table(run_dir, config, well, cache_dir, nuclei_table='nuclei.csv'):
    """ nucleus id (the id of its cell) -> bbox_*, mask, mask_scale, from the merged nuclei table, cached """
    path = merged_table_path(run_dir, config, 'segmentation', well, nuclei_table)
    if not os.path.exists(path):
        raise FileNotFoundError(path)
    cache = os.path.join(cache_dir, '{}_{}_masks.parquet'.format(well, os.path.splitext(nuclei_table)[0]))
    if os.path.exists(cache) and os.path.getmtime(cache) >= os.path.getmtime(path):
        return pd.read_parquet(cache)
    table = read_cells(path)
    table = table[~table.index.duplicated(keep=False)]
    table.index.name = 'cell_id'
    os.makedirs(cache_dir, exist_ok=True)
    table.to_parquet(cache + '.tmp')
    os.replace(cache + '.tmp', cache)
    return table


def object_mask(bbox, encoded, scale):
    """ (r0, c0, mask): full resolution (phenotype pixels) boolean mask of a cell or nucleus over its
    bbox (bbox_x1, bbox_y1, bbox_x2, bbox_y2), upscaled as viewer.tables.Tables.cell_mask does, or None """
    if not isinstance(encoded, str) or not encoded:
        return None
    x1, y1, x2, y2 = (int(v) for v in bbox)
    size, scale = (x2 - x1, y2 - y1), float(scale)
    small = decode_mask(encoded, size, scale)
    rows = np.minimum((np.arange(size[0]) / scale).astype(int), small.shape[0] - 1)
    cols = np.minimum((np.arange(size[1]) / scale).astype(int), small.shape[1] - 1)
    return x1, y1, small[np.ix_(rows, cols)]


def mask_centre(mask):
    """ (row, col) pixel of the centroid of an object_mask, or None if there is no mask or it is empty """
    if mask is None or not mask[2].any():
        return None
    r, c = np.nonzero(mask[2])
    return int(round(mask[0] + r.mean())), int(round(mask[1] + c.mean()))


def inside_fraction(mask, box):
    """ Fraction of the pixels of an object_mask inside box, NaN without a mask """
    if mask is None or not mask[2].any():
        return float('nan')
    r, c = np.nonzero(mask[2])
    r, c = r + mask[0], c + mask[1]
    return float(((r >= box[0]) & (r < box[2]) & (c >= box[1]) & (c < box[3])).mean())


def pt_channel_names(config, cycles):
    """ <cycle>_<channel> names for the phenotype cycles, matched to phenotyping_channels as
    viewer.server.Viewer.cycle_channels does """
    lists = config['phenotyping_channels']
    if not isinstance(lists[0], list):
        lists = [lists]
    names = []
    for i, cycle in enumerate(cycles):
        match = re.fullmatch(r'P(\d+)', cycle)
        index = 0 if cycle == 'PT' else int(match.group(1)) if match else i
        names.append(['{}_{}'.format(cycle, c) for c in lists[min(index, len(lists) - 1)]])
    return names


def bbox_centre(row):
    """ Centre of the bbox, rounded as in make_variant_cell_images """
    return int(int(row.bbox_x1) + row.bbox_x2) // 2, int(int(row.bbox_y1) + row.bbox_y2) // 2


def cell_box(centre, radius):
    """ radius x radius box (radius is the side length) with centre at pixel radius // 2 """
    r0, c0 = centre[0] - radius // 2, centre[1] - radius // 2
    return (r0, c0, r0 + radius, c0 + radius)


def cell_crop(run_images, cycles, channel_names, box):
    """ Every channel of every cycle in box, NaN where a cycle has no image data or fewer channels """
    parts = []
    for cycle, names in zip(cycles, channel_names):
        crop = run_images.cycles[cycle].crop(box)[:len(names)]
        if len(crop) < len(names):
            crop = np.concatenate([crop, np.full((len(names) - len(crop),) + crop.shape[1:], np.nan, crop.dtype)])
        parts.append(crop)
    return np.concatenate(parts)


def pixel_size_um(run_images, cycle):
    """ um per pixel of a phenotype cycle's crops: the nd2 pixel size, divided by the scale its frames
    were stitched with (1 for the reference cycle with phenotype_correction: coordinates); None for tifs """
    images = run_images.cycles[cycle]
    if not images.path.endswith('.nd2'):
        return None
    return float(images.file().voxel_size().x) / float(images.scale)


def parse_cell_ids(values):
    """ --cell-ids values -> list of (well or None, cell id) """
    cells = []
    for value in values:
        if os.path.isfile(value):
            table = pd.read_csv(value)
            if 'cell_id' not in table.columns:
                sys.exit('No cell_id column in ' + value)
            wells = table['well'] if 'well' in table.columns else [None] * len(table.index)
            cells.extend((well if isinstance(well, str) and well else None, int(cell_id))
                         for well, cell_id in zip(wells, table['cell_id']))
            continue
        for item in value.split(','):
            if not item:
                continue
            well, _, cell_id = item.rpartition(':')
            try:
                cells.append((well or None, int(cell_id)))
            except ValueError:
                sys.exit('--cell-ids: {} is not a cell id, well:id or a CSV file'.format(item))
    return cells


def select_cells(table, cells, column):
    """ Rows of table for the (well, cell id) pairs, in their order; exits on unknown or ambiguous ids """
    rows, problems = [], []
    for well, cell_id in cells:
        match = table[(table.cell_id == cell_id) & ((table.well == well) if well else True)]
        name = '{}:{}'.format(well, cell_id) if well else str(cell_id)
        if len(match.index) == 0:
            problems.append('{} not found (or has no {})'.format(name, column))
        elif len(match.index) > 1:
            problems.append('{} is in wells {}; give it as well:id'.format(name, ', '.join(match.well)))
        else:
            rows.append(match.index[0])
    if problems:
        sys.exit('--cell-ids: ' + '; '.join(problems))
    return table.loc[pd.Index(rows).drop_duplicates()]


def seq_box(run_images, box_pt):
    """ The box of bases pixels covering phenotype box box_pt (r0, c0, r1, c1) of the cell tables (the phenotype
    frame, if any), centred on it, with side the phenotype side * bases_scale / phenotype_scale """
    scale = float(run_images.scale)
    r0, c0, r1, c1 = box_pt
    # pixel edges are at index - 0.5, as in viewer.server.Viewer.nominal_box
    corners = np.array([[r0, c0], [r0, c1], [r1, c0], [r1, c1]], dtype=float) - 0.5
    if run_images.frame is not None:
        corners = run_images.frame.frame_to_nominal(corners)
    corners = (corners + 0.5) / scale
    centre = (corners.min(axis=0) + corners.max(axis=0)) / 2
    side = int(round((r1 - r0) / scale))
    b0, b1 = int(round(centre[0] - side / 2)), int(round(centre[1] - side / 2))
    return (b0, b1, b0 + side, b1 + side)


def safe_name(name):
    return re.sub(r'[^\w.+*=-]', '_', name)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('run_dir', help='pipeline run directory (containing config.yaml, rawinput/, stitching/, ...)')
    parser.add_argument('variants', nargs='*', help='values of --column to make images for, e.g. R275P')
    parser.add_argument('--num-cells', '-n', type=int, default=25,
            help='cells per variant image, laid out in a square grid (default 25, the 5x5 grid of make_variant_cell_images)')
    parser.add_argument('--radius', type=int, default=100,
            help='side length of each crop in phenotype pixels (default 100, as in make_variant_cell_images; '
                 '~200 fits most iPSC cells)')
    parser.add_argument('--center', choices=['cell', 'nucleus', 'bbox'], default='cell',
            help='centre crops on the cell mask centroid (default), the nucleus centroid (needs the merged '
                 'nuclei.csv), or the bbox centre as make_variant_cell_images does')
    parser.add_argument('--fit', action='store_true',
            help='only use cells whose whole mask fits in the crop (not applied to --cell-ids cells)')
    parser.add_argument('--column', default='aaChanges', help='cells_reads column the variants are values of (default aaChanges)')
    parser.add_argument('--wells', nargs='+', default=None, help='wells to take cells from (default: every well of the run)')
    parser.add_argument('--cycles', nargs='+', default=None, help='phenotype cycles to include (default: all, e.g. PT P1)')
    parser.add_argument('--seed', type=int, default=12345, help='random_state used to sample cells (default 12345, as in the rule)')
    parser.add_argument('--out-dir', default=None, help='default: <run_dir>/output/variant_images/')
    parser.add_argument('--cache-dir', default=None, help='default: <run_dir>/viewer_cache/')
    parser.add_argument('--cells-table', default='cells.csv')
    parser.add_argument('--reads-table', default='cells_reads.csv')
    parser.add_argument('--list', action='store_true', help='print every variant with its number of cells and exit')
    parser.add_argument('--single', action='store_true',
            help='write each cell as single-channel TIFFs, <out-dir>/<variant>/<well>_cell<id>_<channel>.tif, instead of a grid')
    parser.add_argument('--singleandseq', action='store_true',
            help='as --single, plus single-channel TIFFs of every sequencing cycle over the same area, '
                 '<well>_cell<id>_seq<cycle>_<channel>.tif')
    parser.add_argument('--seq-cycles', nargs='+', default=None,
            help='sequencing cycles for --singleandseq (default: all, e.g. 00 01 ...)')
    parser.add_argument('--cell-ids', nargs='+', default=None,
            help='use these cells instead of a random sample: ids, well:id, comma separated or not, '
                 'or a CSV with a cell_id (and well) column such as an edited <variant>_cells.csv')
    args = parser.parse_args()
    if not args.variants and not args.list and not args.cell_ids:
        parser.error('give at least one variant, --cell-ids, or --list')
    args.single = args.single or args.singleandseq
    if args.num_cells < 1 or args.radius < 1:
        parser.error('--num-cells and --radius must be positive')

    run_dir = os.path.abspath(args.run_dir)
    config = load_config(run_dir)
    inputfiles = find_input_files(run_dir, config)
    wells = args.wells or well_names(config, inputfiles)
    # '1' means well1, as in make_variant_cell_images
    wells = ['well' + w if w not in inputfiles and 'well' + w in inputfiles else w for w in wells]
    cache_dir = args.cache_dir or os.path.join(run_dir, 'viewer_cache')
    out_dir = args.out_dir or os.path.join(run_dir, 'output', 'variant_images')

    tables = []
    for well in wells:
        if well not in inputfiles:
            print('skipping {}: no input files under rawinput/'.format(well), flush=True)
            continue
        try:
            table = well_table(run_dir, config, well, args.column, cache_dir, args.cells_table, args.reads_table)
        except FileNotFoundError as error:
            print('skipping {}: missing {}'.format(well, error), flush=True)
            continue
        tables.append(table.reset_index().assign(well=well))
    if not tables:
        sys.exit('No cell tables found for ' + ', '.join(wells))
    # same row order as make_variant_cell_images, so the same seed samples the same cells
    table = pd.concat(tables, axis=0, ignore_index=True)
    counts = table[args.column].value_counts()

    if args.list:
        for name, count in counts.items():
            print('{}\t{}'.format(name, count))
        return

    selected = None
    if args.cell_ids:
        selected = select_cells(table, parse_cell_ids(args.cell_ids), args.column)
        if not args.variants:
            args.variants = list(selected[args.column].drop_duplicates())
        others = selected[~selected[args.column].isin(args.variants)]
        if len(others.index):
            print('ignoring {} of the --cell-ids cells, whose {} is not one of the variants given'.format(
                    len(others.index), args.column), flush=True)

    missing = [v for v in args.variants if v not in counts.index]
    for variant in missing:
        close = difflib.get_close_matches(variant, [str(v) for v in counts.index], n=5)
        print('No cells with {} {}{}'.format(args.column, variant, '; similar: ' + ', '.join(close) if close else ''), flush=True)
    variants = [v for v in args.variants if v not in missing]
    if not variants:
        sys.exit(1)

    nuclei = {}
    def well_nuclei(well):
        if well not in nuclei:
            try:
                nuclei[well] = nuclei_table(run_dir, config, well, cache_dir)
            except FileNotFoundError as error:
                sys.exit('--center nucleus needs the merged nuclei table, missing {} (make it with '
                         './run.sh segmentation/{}_grid/nuclei.csv)'.format(error, well))
        return nuclei[well]
    if args.center == 'nucleus':
        for well in table.well.unique():
            well_nuclei(well)

    def placement(row):
        """ (centre, box, inside fraction of the cell mask, centre used) of a cell """
        mask = object_mask([getattr(row, name) for name in BBOX_COLUMNS], getattr(row, 'mask', None), getattr(row, 'mask_scale', 1))
        centre, used_centre = None, args.center
        if args.center == 'nucleus':
            nucs = well_nuclei(row.well)
            if row.cell_id in nucs.index:
                nucleus = nucs.loc[row.cell_id]
                centre = mask_centre(object_mask(nucleus[BBOX_COLUMNS], nucleus.get('mask'), nucleus.get('mask_scale', 1)))
            if centre is None:
                used_centre = 'cell'
        if centre is None and args.center != 'bbox':
            centre = mask_centre(mask)
            if centre is None:
                used_centre = 'bbox'
        if centre is None:
            centre = bbox_centre(row)
        box = cell_box(centre, args.radius)
        return centre, box, inside_fraction(mask, box), used_centre

    images = {}
    def well_images(well):
        if well not in images:
            images[well] = RunImages(run_dir, well, config, paths=inputfiles[well])
        return images[well]

    cycles = args.cycles or well_images(table.well.iloc[0]).pt_cycles
    channel_names = pt_channel_names(config, cycles)
    num_channels = sum(len(names) for names in channel_names)
    flat_names = [n for names in channel_names for n in names]
    # um per pixel of each channel
    pixel_sizes = [pixel_size_um(well_images(table.well.iloc[0]), cycle) for cycle, names in zip(cycles, channel_names) for n in names]
    seq_cycles, seq_names, seq_sizes = [], [], []
    if args.singleandseq:
        first = well_images(table.well.iloc[0])
        seq_cycles = args.seq_cycles or first.seq_cycles
        unknown = [c for c in seq_cycles if c not in first.seq_cycles]
        if unknown:
            sys.exit('No sequencing cycle {} (cycles: {})'.format(', '.join(unknown), ', '.join(first.seq_cycles)))
        channels = config.get('sequencing_channels') or ['ch{}'.format(i) for i in range(first.cycles[seq_cycles[0]].read_frame(0).shape[0])]
        seq_names = [['seq{}_{}'.format(cycle, c) for c in channels] for cycle in seq_cycles]
        seq_sizes = [pixel_size_um(first, cycle) for cycle in seq_cycles for c in channels]
    radius = args.radius
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, 'channels.txt'), 'w') as ofile:
        ofile.write('\n'.join(flat_names) + '\n')
    print('Channels:', ', '.join(flat_names), flush=True)
    if any(size is not None for size in pixel_sizes):
        with open(os.path.join(out_dir, 'pixel_size.txt'), 'w') as ofile:
            ofile.write(''.join('{}\t{} um/px\n'.format(n, size) for n, size in
                    zip(flat_names + [n for names in seq_names for n in names], pixel_sizes + seq_sizes)))
        print('Pixel size:', ', '.join(sorted({'{:.4f} um/px'.format(size) for size in pixel_sizes + seq_sizes if size})), flush=True)

    import tifffile
    for variant in variants:
        start = time.time()
        group = table[table[args.column] == variant]
        skipped = 0
        if selected is not None:
            sampled = selected[selected[args.column] == variant]
            side = math.ceil(math.sqrt(len(sampled.index)))
        elif args.fit:
            # the first cells of the same shuffle group.sample(n) takes, skipping ones that don't fit
            keep = []
            for row in group.sample(frac=1, random_state=args.seed).itertuples():
                if placement(row)[2] == 1:
                    keep.append(row.Index)
                    if len(keep) == args.num_cells:
                        break
                else:
                    skipped += 1
            sampled = group.loc[keep]
            side = math.ceil(math.sqrt(args.num_cells))
        else:
            sampled = group.sample(min(args.num_cells, len(group.index)), random_state=args.seed)
            side = math.ceil(math.sqrt(args.num_cells))
        if len(sampled.index) == 0:
            continue
        cell_dir = os.path.join(out_dir, safe_name(variant))
        if args.single:
            os.makedirs(cell_dir, exist_ok=True)
        concat_image = None
        used = []
        for i, row in enumerate(sampled.itertuples()):
            run_images = well_images(row.well)
            for cycle in cycles:
                if cycle not in run_images.cycles:
                    sys.exit('{} has no phenotype cycle {}'.format(row.well, cycle))
            centre, box, inside, used_centre = placement(row)
            section = cell_crop(run_images, cycles, channel_names, box)
            dtype = run_images.cycles[cycles[0]].read_frame(0).dtype
            # parts no frame imaged (NaN in raw_pt.tif) are 0
            section = np.nan_to_num(section, nan=0).astype(dtype)
            files = {}
            if args.single:
                for name, size, channel in zip(flat_names, pixel_sizes, section):
                    file_name = '{}_cell{}_{}.tif'.format(row.well, int(row.cell_id), safe_name(name))
                    options = dict(imagej=True, resolution=(1 / size, 1 / size), metadata={'unit': 'um'}) if size else {}
                    tifffile.imwrite(os.path.join(cell_dir, file_name), channel, **options)
                files = {'files': os.path.join(safe_name(variant), '{}_cell{}_*.tif'.format(row.well, int(row.cell_id)))}
                if args.singleandseq:
                    sbox = seq_box(run_images, box)
                    seq = cell_crop(run_images, seq_cycles, seq_names, sbox)
                    seq = np.nan_to_num(seq, nan=0).astype(run_images.cycles[seq_cycles[0]].read_frame(0).dtype)
                    for name, size, channel in zip([n for names in seq_names for n in names], seq_sizes, seq):
                        file_name = '{}_cell{}_{}.tif'.format(row.well, int(row.cell_id), safe_name(name))
                        options = dict(imagej=True, resolution=(1 / size, 1 / size), metadata={'unit': 'um'}) if size else {}
                        tifffile.imwrite(os.path.join(cell_dir, file_name), channel, **options)
                    files.update({'seq_box_r0': sbox[0], 'seq_box_c0': sbox[1], 'seq_box_r1': sbox[2], 'seq_box_c1': sbox[3]})
            else:
                if concat_image is None:
                    concat_image = np.zeros((num_channels, side * radius, side * radius), dtype)
                r, c = i // side * radius, i % side * radius
                concat_image[:, r:r+radius, c:c+radius] = section
            used.append({**files, 'position': i, 'grid_row': i // side, 'grid_col': i % side, 'well': row.well,
                         'cell_id': int(row.cell_id), 'center': used_centre, 'inside_fraction': round(inside, 4),
                         'box_r0': box[0], 'box_c0': box[1], 'box_r1': box[2], 'box_c1': box[3],
                         **{name: getattr(row, name) for name in BBOX_COLUMNS}})

        path = os.path.join(out_dir, safe_name(variant))
        if not args.single:
            tifffile.imwrite(path + '.tif', concat_image)
        pd.DataFrame(used).to_csv(path + '_cells.csv', index=False)
        fractions = np.array([u['inside_fraction'] for u in used])
        notes = ['{} skipped for not fitting'.format(skipped)] if args.fit else []
        if (fractions < 1).any():
            notes.append('{} cut off by the crop (min {:.0%} of the cell inside)'.format((fractions < 1).sum(), np.nanmin(fractions)))
        fallbacks = collections.Counter(u['center'] for u in used if u['center'] != args.center)
        notes.extend('{} centred on the {} instead'.format(n, c) for c, n in fallbacks.items())
        print('{}: {} of {} cells -> {} ({:.0f}s){}'.format(variant, len(used), len(group),
                cell_dir + '/' if args.single else path + '.tif', time.time() - start,
                '; ' + ', '.join(notes) if notes else ''), flush=True)

    for run_images in images.values():
        run_images.close()


if __name__ == '__main__':
    main()
