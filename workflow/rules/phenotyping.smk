import os
import sys
import glob
import re

##################################################
## Phenotyping
##################################################

def get_phenotyping_pt(wildcards):
    if config['phenotyping']['use_corrected']:
        return phenotyping_dir + '{path}/corrected_pt.tif'
    else:
        return phenotyping_dir + '{path}/raw_pt.tif'


rule make_cell_images:
    """ Create small crops of each cell segmented, useful if the cell images are being provided
    to an image embedding network or similar procedure. The images are cropped to a set size, specified
    in the output filename, with the centroid of the cell in the center of the image. The output
    tifffile has shape (num_cells, num_channels, window_size, window_size). In addition the cell masks
    are cropped and saved as boolean masks with shape (num_cells, window_size, window_size)
    """
    input:
        image = get_phenotyping_pt,
        cells = phenotyping_dir + '{path}/{segmentation_type}_mask.tif',
        cell_table = phenotyping_dir + '{path}/{segmentation_type}.csv',
    output:
        cell_images = phenotyping_dir + '{path}/{segmentation_type}_crops_{window,\d+}.tif',
        mask_images = phenotyping_dir + '{path}/{segmentation_type}_mask_crops_{window,\d+}.tif',
    resources:
        mem_mb = lambda wildcards, input: size_mb(input) * 2.5 + 5000
    run:
        import numpy as np
        import tifffile
        import pandas
        
        #cell_table = np.genfromtxt(input.cell_table, delimiter=',', dtype=None, names=None)
        cell_table = pandas.read_csv(input.cell_table, index_col=0)

        if len(cell_table.index) == 0:
            os.system('touch {}'.format(output.cell_images))
            os.system('touch {}'.format(output.mask_images))

        else:
            cells = tifffile.imread(input.cells)
            image = tifffile.imread(input.image)

            image = image.reshape(-1, *image.shape[2:])
            debug (image.shape)

            window = int(wildcards.window)
            window_low = window // 2
            window_high = window - window_low

            cell_images = np.zeros((len(cell_table), image.shape[0], window, window), image.dtype)
            mask_images = np.zeros((len(cell_table), window, window), dtype=np.uint8) # bool images are not memory mappable

            for i, cell_index in enumerate(cell_table.index):
                debug (cell_index)
                centroid = int(cell_table['xpos'][cell_index]), int(cell_table['ypos'][cell_index])
                x1, x2, y1, y2 = centroid[0] - window_low, centroid[0] + window_high, centroid[1] - window_low, centroid[1] + window_high
                x1, x2, y1, y2 = max(0, x1), min(cells.shape[0], x2), max(0, y1), min(cells.shape[1], y2)
                debug (x1, x2, y1, y2)
                subset = image[:,x1:x2,y1:y2]
                mask = cells[x1:x2,y1:y2] == i + 1
                x1, x2 = window_low - (centroid[0] - x1), window_low + (x2 - centroid[0])
                y1, y2 = window_low - (centroid[1] - y1), window_low + (y2 - centroid[1])
                cell_images[i,:,x1:x2,y1:y2] = subset
                mask_images[i,x1:x2,y1:y2] = mask

            tifffile.imwrite(output.cell_images, cell_images)
            tifffile.imwrite(output.mask_images, mask_images)

def get_webdataset_tiles(wildcards):
    """ (tile_x, tile_y, tile_dir) for each phenotyping grid tile of the well, in grid index order (x * grid_size + y)
    """
    grid_size = config.get('phenotyping_grid_size', 1)
    if grid_size == 1:
        # without a phenotyping grid the well level image, relabeled masks and cell table are in segmentation_dir
        return [(0, 0, segmentation_dir + wildcards.well)]
    return [(x, y, phenotyping_dir + '{}_grid{}/tile{:02}x{:02}y'.format(wildcards.well, grid_size, x, y))
            for x in range(grid_size) for y in range(grid_size)]

def webdataset_mask_types():
    # nuclei labels only line up with cell labels when the masks are matched
    if config['segmentation'].get('match_masks', False):
        return ['cells', 'nuclei']
    return ['cells']

def parse_size(value):
    """ Size in bytes from a number or a string like '500MB', '1GB', '2GiB' """
    if isinstance(value, (int, float)):
        return int(value)
    units = {'': 1, 'b': 1, 'kb': 1e3, 'mb': 1e6, 'gb': 1e9, 'tb': 1e12, 'kib': 2**10, 'mib': 2**20, 'gib': 2**30, 'tib': 2**40}
    match = re.fullmatch(r'\s*([\d.eE+]+)\s*([a-zA-Z]*)\s*', str(value))
    if match is None or match.group(2).lower() not in units:
        raise ValueError('Could not parse size {!r}, expected a number of bytes or eg "500MB", "1GB"'.format(value))
    return int(float(match.group(1)) * units[match.group(2).lower()])

def webdataset_tile_mem_mb(wildcards, input):
    # tiles are processed one at a time, so memory scales with the largest tile, not the well
    sizes = [os.path.getsize(path) / 1e6 for path in input.images if os.path.exists(path)]
    return (max(sizes) if sizes else 1000) * 3 + 5000

rule make_cell_webdataset:
    """ Writes a WebDataset of crops of every cell in a well, for streaming into training or embedding code.
    The output directory holds only the tar shards, {well}_cell_crops_{pipeline}_{crop_size}-000000.tar, -000001.tar, ...
    A new shard is started once the current one reaches phenotyping.webdataset_shard_size (default 1GB), so shards
    can go over it by at most one sample.

    Each sample has the key '{well}_{cell_index}' and contains:
        image.npy: (num_channels, crop_size, crop_size) phenotype image crop centered on the cell
        mask.npy: (num_masks, crop_size, crop_size) uint8 masks of only this cell, channel order in json['mask_channels']
            (cell, nucleus if segmentation.match_masks is set, otherwise cell only)
        json: the cell's genotype columns (cell table + reads/barcode calls, no cellprofiler features), plus:
            table: path of the well table with the cellprofiler features, {well}_grid.cellprofiler_{pipeline}.cells_full.csv
            cell_index: the cell's value in the index column of that table (pandas .loc)
            table_row: the cell's 0 based row in that table, not counting the header (pandas .iloc), null if missing
            tile_index, tile_x, tile_y: phenotyping grid tile, matches pheno_tile_index in the table
            tile_row: row of the cell in the tile's cell table
            object_number: tile_row + 1, the label in the tile masks and the cellprofiler ObjectNumber for the tile
            crop_bbox_tile: x1, y1, x2, y2 of the crop in tile pixels, crops past the tile edge are zero padded
    """
    input:
        images = lambda wildcards: [tile_dir + ('/corrected_pt.tif' if config['phenotyping']['use_corrected'] else '/raw_pt.tif')
                for x, y, tile_dir in get_webdataset_tiles(wildcards)],
        masks = lambda wildcards: [tile_dir + '/' + mask_type + '_mask.tif'
                for x, y, tile_dir in get_webdataset_tiles(wildcards) for mask_type in webdataset_mask_types()],
        tables = lambda wildcards: [tile_dir + '/cells.csv' for x, y, tile_dir in get_webdataset_tiles(wildcards)],
        cell_table = segmentation_dir + '{well}_grid/cells.csv',
        reads = sequencing_dir + '{well}_grid/cells_reads.csv',
        well_table = output_dir + '{well}_grid.cellprofiler_{pipeline}.cells_full.csv',
    output:
        outdir = directory(output_dir + '{well}_cell_crops_{pipeline}_{crop_size}/'),
    params:
        shard_size = parse_size(config['phenotyping'].get('webdataset_shard_size', '1GB')),
        mask_types = webdataset_mask_types(),
        tiles = get_webdataset_tiles,
    wildcard_constraints:
        well = '|'.join(map(re.escape, wells)),
        pipeline = '[^/.]+',
        crop_size = '\d+',
    resources:
        mem_mb = webdataset_tile_mem_mb,
    run:
        import json
        import numpy as np
        import pandas
        import tifffile
        import webdataset

        window = int(wildcards.crop_size)
        window_low = window // 2
        window_high = window - window_low
        num_masks = len(params.mask_types)
        channel_names = [name for channels in config['phenotyping_channels'] for name in channels]
        mask_names = ['nucleus' if mask_type == 'nuclei' else 'cell' for mask_type in params.mask_types]
        # stitched images are float32 holding raw 16 bit camera values, with nan marking areas with no image
        to_uint16 = not config['phenotyping']['use_corrected']

        # genotype columns, joined the same way as merge_phenotype_genotype but without the cellprofiler features
        genotype_table = pandas.read_csv(input.cell_table, index_col=0)
        genotype_table = genotype_table.join(pandas.read_csv(input.reads, index_col=0).drop(columns=['file_index', 'file_path'], errors='ignore'))
        genotype_table = genotype_table.drop(columns=[col for col in genotype_table.columns if col.startswith('mask')])

        # only the index column of the cellprofiler well table is needed to find each cell's row
        well_index = pandas.read_csv(input.well_table, usecols=[0]).iloc[:,0]
        table_rows = {cell: row for row, cell in enumerate(well_index)}

        os.makedirs(output.outdir, exist_ok=True)
        name = os.path.basename(output.outdir.rstrip('/'))
        # maxcount is effectively unlimited, shards are split by size only
        writer = webdataset.ShardWriter(os.path.join(output.outdir, name + '-%06d.tar'),
                maxcount=10**12, maxsize=params.shard_size)

        for tile_index, (tile_x, tile_y, tile_dir) in enumerate(params.tiles):
            table = pandas.read_csv(input.tables[tile_index], index_col=0)
            if len(table.index) == 0:
                continue

            image = tifffile.memmap(input.images[tile_index], mode='r')
            image = image.reshape(-1, *image.shape[-2:])
            masks = [tifffile.imread(path) for path in input.masks[tile_index*num_masks:(tile_index+1)*num_masks]]
            debug ('tile', tile_index, image.shape, len(table.index), 'cells')

            for tile_row, cell_index in enumerate(table.index):
                cell = table.loc[cell_index]
                center = (int(cell['bbox_x1']) + int(cell['bbox_x2'])) // 2, (int(cell['bbox_y1']) + int(cell['bbox_y2'])) // 2
                x1, x2 = max(0, center[0] - window_low), min(image.shape[1], center[0] + window_high)
                y1, y2 = max(0, center[1] - window_low), min(image.shape[2], center[1] + window_high)
                ox1, ox2 = window_low - (center[0] - x1), window_low + (x2 - center[0])
                oy1, oy2 = window_low - (center[1] - y1), window_low + (y2 - center[1])

                section = np.nan_to_num(np.asarray(image[:,x1:x2,y1:y2]), nan=0)
                if to_uint16:
                    section = np.clip(np.rint(section), 0, 65535).astype(np.uint16)
                cell_image = np.zeros((image.shape[0], window, window), section.dtype)
                cell_image[:,ox1:ox2,oy1:oy2] = section

                object_number = tile_row + 1
                cell_mask = np.zeros((num_masks, window, window), np.uint8)
                for i, mask in enumerate(masks):
                    cell_mask[i,ox1:ox2,oy1:oy2] = mask[x1:x2,y1:y2] == object_number

                row = genotype_table.loc[cell_index] if cell_index in genotype_table.index else cell.drop([col for col in cell.index if col.startswith('mask')])
                metadata = json.loads(row.to_json())
                metadata.update(
                    well = wildcards.well,
                    table = input.well_table,
                    cell_index = int(cell_index),
                    table_row = table_rows.get(cell_index),
                    tile_index = tile_index,
                    tile_x = tile_x,
                    tile_y = tile_y,
                    tile_row = tile_row,
                    object_number = object_number,
                    crop_bbox_tile = [center[0] - window_low, center[1] - window_low, center[0] + window_high, center[1] + window_high],
                    crop_size = window,
                    channels = channel_names,
                    mask_channels = mask_names,
                )

                key = '{}_{}'.format(wildcards.well, cell_index)
                writer.write({'__key__': key, 'image.npy': cell_image, 'mask.npy': cell_mask, 'json': metadata})

            del image, masks

        writer.close()

rule extract_embeddings:
    input:
        cell_images = phenotyping_dir + '{path}/cells_crops_100.tif',
        cells = phenotyping_dir + '{path}/cells.csv',
    output:
        embeddings = phenotyping_dir + '{path}/embeddings_morphem{cycle,|_cycle\d+}.csv',
    resources:
        mem_mb = lambda wildcards, input: size_mb(input) * 7 + 5000,
        cuda = 1,
    run:
        import starcall.embedding
        import pandas
        import tifffile

        images = tifffile.imread(input.cell_images)
        debug (images.shape)
        features = starcall.embedding.morphem(images, device='cuda', debug=True, progress=True)

        cells_table = pandas.read_csv(input.cells, index_col=0)

        feature_table = pandas.DataFrame({'morphem-{:04}'.format(i): features[:,i] for i in range(features.shape[1])}, index=cells_table.index)
        feature_table.to_csv(output.embeddings)

rule calc_features:
    input:
        cell_table = phenotyping_dir + '{path}/cells.csv',
        cells = phenotyping_dir + '{path}/cells_mask.tif',
        nuclei = phenotyping_dir + '{path}/nuclei_mask.tif',
        image = get_phenotyping_pt,
    output:
        features = phenotyping_dir + '{path}/features.csv'
    resources:
        mem_mb = lambda wildcards, input, attempt: size_mb(input) * 2 + 5000
    run:
        import tifffile
        import numpy as np
        import pandas
        import skimage.measure
        import starcall.utils

        cell_table = pandas.read_csv(input.cell_table, index_col=0)
        cells, nuclei = tifffile.imread(input.cells), tifffile.imread(input.nuclei)
        image = tifffile.imread(input.image)
        image = image.reshape(-1, *image.shape[2:])

        all_props = skimage.measure.regionprops(cells, image.transpose(1,2,0))
        all_props = {props.label: props for props in all_props}

        features = {}

        for i, (cell_index, cell) in enumerate(starcall.utils.simple_progress(list(cell_table.iterrows()))):
            x1, y1 = int(cell.bbox_x1), int(cell.bbox_y1) + 1
            x2, y2 = int(cell.bbox_x2), int(cell.bbox_y2) + 1
            cell_mask = cells[x1:x2,y1:y2] == i + 1
            nucleus_mask = nuclei[x1:x2,y1:y2] == i + 1
            image_section = image[:,x1:x2,y1:y2]
            props = all_props[i+1]

            for prop in props:
                if type(props[prop]) in (float, int):
                    features.setdefault(prop, []).append(props[prop])

            for maskname, mask in [('cell', cell_mask), ('nucleus', nucleus_mask), ('cytoplasm', cell_mask & ~nucleus_mask)]:
                for channel in range(len(config['phenotyping_channels'])):
                    basename = '{}_ch{}'.format(maskname, channel)
                    masked_section = image_section[channel,mask]

                    percentiles = [0,1,5,50,95,99,100]
                    values = np.array([0] * len(percentiles))
                    area_mean, area_sum = 0, 0
                    if masked_section.size > 0:
                        values = np.percentile(masked_section, percentiles)
                        area_mean = masked_section.mean()
                        area_sum = masked_section.sum()

                    for percent, val in zip(percentiles, values):
                        feature_name = basename + '_{}percentile'.format(percent)
                        features.setdefault(feature_name, []).append(val)

                    features.setdefault(basename + '_min', []).append(values[0])
                    features.setdefault(basename + '_max', []).append(values[-1])
                    features.setdefault(basename + '_mean', []).append(area_mean)
                    features.setdefault(basename + '_sum', []).append(area_sum)

        features = pandas.DataFrame(features, index=cell_table.index)
        features.to_csv(output.features)

##################################################
## Phenotyping with cellprofiler
##################################################

rule extract_cellprofiler_channel:
    """ Copies a single channel from the phenotype images, as cellprofiler requires each channel to be as separate image
    """
    input:
        image = get_phenotyping_pt,
    output:
        image = temp(phenotyping_dir + '{path}/cellprofiler{cycle}/channel{channel,\d+\.\d+}.tif'),
    wildcard_constraints:
        cycle = '|cycle\d+',
    resources:
        mem_mb = lambda wildcards, input, attempt: 1000 * (1 + 0.5 * (attempt - 1)),
    run:
        import numpy as np
        import tifffile

        image = tifffile.memmap(input.image, mode='r')
        cycle, chan = wildcards.channel.split('.')
        #fill nans from stitching with 0 otherwise it crashes cellprofiler
        #nans were introduced to track no image regions previously (and required some datatype changes) - but the orignal data was uint16
        #So all stitched images are float32 holding raw 16 bit camera values, cellprofiler only rescales integer images to 0-1
        #It can crash when rescaling float32 data so clip so out of range values and cast back to uint16
        channel = np.nan_to_num(image[int(cycle),int(chan)], nan=0)
        tifffile.imwrite(output.image, np.clip(np.rint(channel), 0, 65535).astype(np.uint16))
        

max_num_channels = max(len(channels) for channels in config['phenotyping_channels'])

def get_channels(wildcards):
    params_channels = config['phenotyping'].get('channels', None)
    if wildcards.cycle != '':
        cycle = int(wildcards.cycle[5:])
        channel_indices = [(cycle, i) for i in range(len(config['phenotyping_channels'][cycle]))]
    elif params_channels is not None:
        channel_indices = [channel_index_phenotyping(chan) for chan in params_channels]
    else:
        channel_indices = []
        for cycle, channels in enumerate(config['phenotyping_channels']):
            channel_indices.extend((cycle, i) for i in range(len(channels)))
    return [phenotyping_dir + '{path}/cellprofiler{cycle}/channel' + str(cycle) + '.' + str(chan) + '.tif' for cycle,chan in channel_indices]


rule copy_cellprofiler_files:
    """ Ensures all input for cellprofiler is in the correct format and location. writes the file list
    that is read in by the cellprofiler pipeline.
    """
    input:
        #image = stitching_dir + '{path}/cycle' + phenotype_cycle + '.tif',
        #image = get_phenotyping_pt,
        images = get_channels,
        cells = phenotyping_dir + '{path}/cells_mask.tif',
        nuclei = phenotyping_dir + '{path}/nuclei_mask.tif',
        #puncta = phenotyping_dir + '{path}/puncta_mask.tif',
        #lines = phenotyping_dir + '{path}/line_mask.tif',
    output:
        file_list = phenotyping_dir + '{path}/cellprofiler{cycle}/files.csv',
        #images = expand(phenotyping_dir + '{path}/cellprofiler{cycle}/channel{channel}.tif', channel=range(max_num_channels), allow_missing=True),
        cells = temp(phenotyping_dir + '{path}/cellprofiler{cycle}/cells.tif'),
        nuclei = temp(phenotyping_dir + '{path}/cellprofiler{cycle}/nuclei.tif'),
        #puncta = phenotyping_dir + '{path}/cellprofiler/puncta.tif',
        #lines = phenotyping_dir + '{path}/cellprofiler/lines.tif',
    wildcard_constraints:
        cycle = '|cycle\d+',
    params:
        #cycle = parse_param('cycle', None)
        channels = config['phenotyping'].get('channels', None),
    resources:
        mem_mb = lambda wildcards, input, attempt: 1000 * (1 + 0.5 * (attempt - 1)),
    run:
        import numpy as np
        import tifffile

        with open(output.file_list, 'w') as ofile:
            if len(input) - len(input.images) > 2:
                ofile.write(','.join(['FileName_CH{}'.format(i) for i in range(len(input.images))]) + ',FileName_Cells,FileName_Nuclei,FileName_Puncta,FileName_Line\n')
            else:
                ofile.write(','.join(['FileName_CH{}'.format(i) for i in range(len(input.images))]) + ',FileName_Cells,FileName_Nuclei\n')

            for i, path in enumerate(input.images):
                ofile.write(os.path.basename(path) + ',')

            startindex = len(input.images)
            for i, path, outpath in zip(range(len(input) - startindex), input[startindex:], output[1:]):
                debug (i, path, outpath)
                with tifffile.TiffFile(path) as cells_file:
                    dtype = cells_file.pages[0].dtype

                if dtype != np.uint16:
                    image = tifffile.imread(path)
                    if image.max() > np.iinfo(np.uint16).max:
                        assert dtype == np.uint16, (
                            "Segmentation input to cellprofiler must be in uint16 form. "
                            "'{}' has dtype {}, this may be due to there being more than 65535 "
                            "cells in the image. To solve this increase the grid size for phenotyping "
                            " in config.yaml.".format(path, dtype))
                    else:
                        tifffile.imwrite(outpath, image.astype(np.uint16))
                else:
                    #os.symlink(os.path.relpath(path, os.path.dirname(outpath)), outpath)
                    os.link(path, outpath)

                if i != 0:
                    ofile.write(',')
                ofile.write(os.path.basename(outpath))

            ofile.write('\n')


def find_pipeline(wildcards):
    pipeline = glob.glob('*{}.cppipe'.format(wildcards.pipeline))
    if len(pipeline) != 1:
        return wildcards.pipeline + '.cppipe'
    return pipeline[0]

rule run_cellprofiler:
    input:
        file_list = phenotyping_dir + '{path}/cellprofiler{cycle}/files.csv',
        #images = expand(phenotyping_dir + '{path}/cellprofiler{cycle}/channel{channel}.tif', channel=range(len(config['phenotyping_channels'])), allow_missing=True),
        images = get_channels,
        cells = phenotyping_dir + '{path}/cellprofiler{cycle}/cells.tif',
        nuclei = phenotyping_dir + '{path}/cellprofiler{cycle}/nuclei.tif',
        #puncta = phenotyping_dir + '{path}/cellprofiler/puncta.tif',
        #lines = phenotyping_dir + '{path}/cellprofiler/lines.tif',
        pipeline = find_pipeline,
        #pipeline = '{pipeline}.cppipe',
    output:
        #data = phenotyping_dir + '{path}/cellprofiler_{pipeline,[^./]+}.csv',
        #mark = phenotyping_dir + '{path}/cellprofiler/{pipeline,[^./]+}/mark',
        cell_file = temp(phenotyping_dir + '{path}/cellprofiler{cycle,|cycle\d+}/{pipeline}/Cells.csv'),
    params:
        cellprofiler_executable = config['phenotyping'].get('cellprofiler_executable', 'cellprofiler'),
    resources:
        mem_mb = lambda wildcards, input, attempt: (2000 + 110 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
    threads: 2
    conda:
        'cp4'
        #'../envs/cellprofiler.yaml'
    #retries: 2
    shell:
        '{params.cellprofiler_executable} -c -r -p {input.pipeline} -i ' + phenotyping_dir + '{wildcards.path}/cellprofiler{wildcards.cycle} -o ' + phenotyping_dir + '{wildcards.path}/cellprofiler{wildcards.cycle}/{wildcards.pipeline}'
        # This command will ignore error from cellprofiler, sometimes necessary if there is a bug:
        #'cellprofiler -c -r -p {input.pipeline} -i ' + phenotyping_dir + '{wildcards.path}/cellprofiler -o ' + phenotyping_dir + '{wildcards.path}/cellprofiler/{wildcards.pipeline} || (test $? = 1 -o $? = 137 && echo \'""\' > {output.cell_file} )'
        #'~/miniconda3/envs/cp4/bin/cellprofiler -c -r -p {input.pipeline} -i ' + phenotyping_dir + '{wildcards.path}/cellprofiler -o ' + phenotyping_dir + '{wildcards.path}/cellprofiler/{wildcards.pipeline}'

rule copy_cellprofiler_output:
    input:
        cell_file = phenotyping_dir + '{path}/cellprofiler{cycle}/{pipeline}/Cells.csv'
    output:
        data = temp(phenotyping_dir + '{path}/cellprofiler{cycle,|cycle\d+}_{pipeline,[^./]+}.csv'),
    resources:
        mem_mb = lambda wildcards, input, attempt: 1000 * (1 + 0.5 * (attempt - 1)),
    run:
        import pandas
        '''
        command = '~/miniconda3/envs/cp4/bin/cellprofiler -c -r -p {pipeline_file} -i {proc}{path}/cellprofiler -o {proc}{path}/cellprofiler/{pipeline}'
        command = command.format(proc=phenotyping_dir, path=wildcards.path, pipeline=wildcards.pipeline, pipeline_file=input.pipeline)
        print (command)
        status = os.system(command)
        code = os.waitstatus_to_exitcode(status)
        debug ("Exit code", code)
        assert code not in (137,), "Cellprofiler failed in an unexpected way"

        table_path = phenotyping_dir + wildcards.path + '/cellprofiler/' + wildcards.pipeline + '/Cells.csv'
        if code == 0:
            table = pandas.read_csv(table_path, index_col=0)
        else:
            table = pandas.DataFrame()
        #os.system('ln -s "{}" "{}"'.format(os.path.relpath(table_path, os.path.dirname(output.data)), output.data))
        '''
        table = pandas.read_csv(input.cell_file, index_col=0)
        table.to_csv(output.data)

        #os.system('touch {}'.format(output.mark))


##################################################
## Custom segmentation for LMNA phenotyping
##################################################

rule run_special_segmentation:
    input:
        segmentation_dir + '{path}/cells.csv',
        get_phenotyping_pt,
        segmentation_dir + '{path}/cells_mask.tif',
        segmentation_dir + '{path}/nuclei_mask.tif',
    output:
        phenotyping_dir + '{path}/puncta_mask.tif',
        phenotyping_dir + '{path}/line_mask.tif',
    resources:
        cuda = 1,
        mem_mb = lambda wildcards, input, attempt: size_mb(input) * 2 + 4000,
    run:
        command = '~/miniconda3/envs/ai/bin/python3 segment_lmna.py {} {}'.format(' '.join(input), ' '.join(output))
        code = os.system(command)
        assert code == 0

##################################################
## Merging phenotype tables
##################################################

def get_other_tables(wildcards):
    return [phenotyping_dir + '{path}/' + name + '.csv' for name in wildcards.phenotype_tables.split('.')]

rule merge_tables_phenotype:
    input:
        cell_table = segmentation_dir + '{path}/cells.csv',
        other_tables = get_other_tables,
    output:
        table = temp(phenotyping_dir + '{path}/{phenotype_tables}.cells_phenotype.csv'),
    resources:
        mem_mb = lambda wildcards, input, attempt: (1000 + 1.5 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
    run:
        import pandas

        cell_table = pandas.read_csv(input.cell_table, index_col=0)
        index = cell_table.index
        #cell_table = cell_table.reset_index(drop=True)
        #table = pandas.concat([cell_table] + [pandas.read_csv(path).iloc[:len(cell_table.index),:] for path in input.other_tables], axis=1)
        table = pandas.concat([pandas.read_csv(path).iloc[:len(cell_table.index),:] for path in input.other_tables], axis=1)
        table = table.set_index(index[:len(table)])
        table.to_csv(output.table)

def get_grid_filenames_pheno(wildcards):
    grid_size = int(wildcards.grid_size)
    numbers = ['{:02}'.format(i) for i in range(grid_size)]
    return expand(phenotyping_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{type}.cells_phenotype.csv', x=numbers, y=numbers, allow_missing=True)

rule merge_grid_pheno_tables:
    input:
        tables = get_grid_filenames_pheno,
        #composite = stitching_dir + '{well}_grid{grid_size}/grid_composite.json',
    output:
        table = temp(phenotyping_dir + '{well}_grid{grid_size,\d+}/{type,[^/]*}.cells_phenotype.csv'),
    resources:
        #mem_mb = lambda wildcards, input: input.size_mb * 50 + 5000
        mem_mb = 5000
    wildcard_constraints:
        #possible_output_dir = '(' + output_dir + ')|',
        type = '[^/]+',
    run:
        def row_func(row):
            i = row['file_index']
            row['pheno_file_path'] = row['file_path']
            row['pheno_tile_index'] = i
            row['pheno_tile_x'] = i // int(wildcards.grid_size)
            row['pheno_tile_y'] = i % int(wildcards.grid_size)

        merge_csv_files(input.tables, output.table, extra_columns=['pheno_file_path', 'pheno_tile_x', 'pheno_tile_y', 'pheno_tile_index'], row_func=row_func)


phenotyping_grid_size = config.get('phenotyping_grid_size', 1)

rule link_merged_grid_phenotype:
    input:
        ((phenotyping_dir + '{well}_grid' + str(phenotyping_grid_size) + '/{type}.cells_phenotype.csv')
                if phenotyping_grid_size != 1 else
                (phenotyping_dir + '{well}/{type}.cells_phenotype.csv')),
    output:
        temp(phenotyping_dir + '{well}_grid/{type,[^/]*}.cells_phenotype.csv'),
    localrule: True
    wildcard_constraints:
        type = '[^/]+',
    shell:
        "cp -l {input[0]} {output[0]}"

ruleorder: link_merged_grid_phenotype > merge_tables_phenotype


