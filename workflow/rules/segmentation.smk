import os
import glob
import re

wildcard_constraints:
    output_dir = '|'.join([sequencing_dir, segmentation_dir, phenotyping_dir]),
    path_nogrid2 = '((?!_grid)[^.])*',
    grid = '|_grid{}'.format(config.get('segmentation_grid_size', 1)),
    unmatched = '_unmatched' if config['segmentation'].get('match_masks', False) else '()',

def limit_threads(threads, method):
    """ Limits the segmentation model to the job's threads. By default torch and tensorflow start threads on every
    core of the node, and with many segmentation jobs on one node they compete for cores. Call after importing
    starcall.segmentation, as importing tensorflow first loads an older libstdc++ that matplotlib can't use.
    """
    for name in ['OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS']:
        os.environ[name] = str(threads)
    if method == 'cellpose':
        import torch
        torch.set_num_threads(threads)
    elif method == 'stardist':
        import tensorflow
        tensorflow.config.threading.set_intra_op_parallelism_threads(threads)
        tensorflow.config.threading.set_inter_op_parallelism_threads(min(2, threads))

rule segment_nuclei:
    """ Uses Stardist to segment the nuclei of cells in the phenotyping
    images. Takes one phenotyping channel as a nuclear channel. Outputs
    an image with integer masks for each cell.

    Params:
        nuclearchannel: The phenotyping channel to perform segmentation on, should be
            an integer index or one of the phenotyping channels specified in config.yaml
    """
    input:
        (segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/corrected_pt.tif'
                if config['segmentation']['use_corrected'] else
                segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/raw_pt.tif'),
    output:
        # grid is included twice as segmentation on grid tiles needs to be merged, so the output is marked with '_grid'
        #removing temp for mask check debugging
        temp(segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/nuclei{nuclearchannel}_mask{unmatched}{grid}.tif'),
        # area and bbox dimensions of every mask before filtering, with filter results
        segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/nuclei{nuclearchannel}_mask_sizes{unmatched}{grid}.tsv',
    params:
        nuclearchannel = parse_param('nuclearchannel', config['segmentation']['channels'][0]),
        method = config['segmentation']['nuclei_method'],
        min_area = config['segmentation']['nuclei_segmentation_filter_min_area'],
        min_bbox = config['segmentation']['nuclei_segmentation_filter_min_bbox'],
    wildcard_constraints:
        nuclearchannel = '|_nuclearchannel' + phenotyping_channel_regex,
    resources:
        # stardist peaks around 26x the input size (169 GB for a 6.4 GB raw_pt.tif), more on each retry
        #mem_mb = lambda wildcards, input, attempt: (size_mb(input) * 32 + 10000) * attempt,
        mem_mb = lambda wildcards, input, attempt: (2000 + 34 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
        #cuda = 1,
    threads: 3
    run:
        import numpy as np
        import tifffile
        import pandas
        import starcall.segmentation
        import skimage.segmentation

        limit_threads(threads, params.method)

        nuclearchannel = channel_index_phenotyping(params.nuclearchannel)

        data = tifffile.memmap(input[0], mode='r')
        
        if data.shape[3] < 32:
            data = data.transpose(3,0,1,2)
        #data = data.reshape(-1, *data.shape[2:])

        dapi = data[nuclearchannel[0],nuclearchannel[1]]
        #fill dapi nans with 0s before segmentation 
        dapi = np.nan_to_num(dapi, nan=0.0)
        if np.all(dapi == 0): #changing the output to be a blank 2d matrix 
            tifffile.imwrite(output[0], np.zeros(dapi.shape, dtype = np.uint16))
            pandas.DataFrame(columns=starcall.segmentation.FILTER_TABLE_COLUMNS).to_csv(output[1], sep='\t', index=False)
        else:
            del data
            nuclei = starcall.segmentation.segment_nuclei(dapi, method=params.method)
            debug ('Found', nuclei.max(), 'nuclei (prefilter)')
            #nuclei, fmap, rmap = skimage.segmentation.relabel_sequential(skimage.segmentation.clear_border(nuclei))
            nuclei, sizes = starcall.segmentation.filter_segmentation(nuclei, min_area = params.min_area, min_bbox = params.min_bbox, return_table = True)
            debug ('Found', nuclei.max(), 'nuclei (postfilter)')
            tifffile.imwrite(output[0], nuclei)
            sizes.to_csv(output[1], sep='\t', index=False)


rule segment_cells:
    """ Segments phenotype images to find cell boundaries, used to group reads and calculate cell phenotype features.
    Takes two channels as input, a nuclear channel and a cytoplasm channel.

    With segmentation.cells_method: 'expand_nuclei' no cell model is run: the nuclei mask of the same tile
    is expanded into the surrounding background by up to segmentation.nuclei_expansion_distance pixels
    (skimage.segmentation.expand_labels), and the expanded labels are used as the cell masks.

    Params:
        nuclearchannel, cytochannel: The phenotyping channels to perform segmentation on, should be
            an integer index or one of the phenotyping channels specified in config.yaml
    """
    input:
        (segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/nuclei{nuclearchannel}_mask{unmatched}{grid}.tif'
                if config['segmentation']['cells_method'] == 'expand_nuclei' else
                segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/corrected_pt.tif'
                if config['segmentation']['use_corrected'] else
                segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/raw_pt.tif'),
    output:
        #removed temp for mask check debugging
        temp(segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/cells{diameter}{nuclearchannel}{cytochannel}_mask{unmatched}{grid}.tif'),
        # area and bbox dimensions of every mask before filtering, with filter results
        segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/cells{diameter}{nuclearchannel}{cytochannel}_mask_sizes{unmatched}{grid}.tsv',
    resources:
        # cellpose peaks around 8.4x the input size (54 GB for a 6.4 GB raw_pt.tif), more on each retry
        #mem_mb = lambda wildcards, input, attempt: (size_mb(input) * 12 + 10000) * attempt,
        mem_mb = lambda wildcards, input, attempt: (2000 + 11 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
        #cuda = 1,
    params:
        expansion_distance = config['segmentation'].get('nuclei_expansion_distance', 25),
        diameter = parse_param('diameter', config['segmentation']['diameter']),
        nuclearchannel = parse_param('nuclearchannel', config['segmentation']['channels'][0]),
        cytochannel = parse_param('cytochannel', config['segmentation']['channels'][1]),
        method = config['segmentation']['cells_method'],
        min_area = config['segmentation']['cell_segmentation_filter_min_area'],
        min_bbox = config['segmentation']['cell_segmentation_filter_min_bbox'],
        use_nuclei_channel = config['segmentation']['use_cytoplasm_and_nuclei']
    wildcard_constraints:
        diameter = '|_diameter\d+',
        nuclearchannel = '|_nuclearchannel' + phenotyping_channel_regex,
        cytochannel = '|_cytochannel' + phenotyping_channel_regex,
    threads: 4
    run:
        import numpy as np
        import starcall.segmentation
        import tifffile
        import pandas
        import logging
        import skimage.segmentation

        if params.method == 'expand_nuclei':
            nuclei = tifffile.imread(input[0])
            if nuclei.max() == 0:
                tifffile.imwrite(output[0], np.zeros(nuclei.shape, dtype = np.uint16))
                pandas.DataFrame(columns=starcall.segmentation.FILTER_TABLE_COLUMNS).to_csv(output[1], sep='\t', index=False)
            else:
                # labels keep the ids of their nuclei, so matching to the nuclei mask is one to one
                cells = skimage.segmentation.expand_labels(nuclei, distance = params.expansion_distance)
                del nuclei
                debug ('Expanded', cells.max(), 'nuclei by', params.expansion_distance, 'px (prefilter)')
                cells, sizes = starcall.segmentation.filter_segmentation(cells, min_area = params.min_area, min_bbox = params.min_bbox, return_table = True)
                debug ('Found', cells.max(), 'cells (postfilter)')
                tifffile.imwrite(output[0], cells)
                sizes.to_csv(output[1], sep='\t', index=False)
            return

        limit_threads(threads, params.method)

        nuclearchannel = channel_index_phenotyping(params.nuclearchannel)
        cytochannel = channel_index_phenotyping(params.cytochannel)

        use_gpu = hasattr(resources, 'cuda') and resources.cuda == 1

        debug ('channel indices', nuclearchannel, cytochannel)

        logging.basicConfig(level=logging.INFO)

        data = tifffile.memmap(input[0], mode='r')
        debug (data.shape)
        if data.shape[3] < 32:
            data = data.transpose(3,0,1,2)
        debug (data.shape)
        #data = data.reshape(-1, *data.shape[2:])

        debug(data.shape)

        dapi = data[nuclearchannel[0],nuclearchannel[1]]
        cyto = data[cytochannel[0],cytochannel[1]]
        #fill nans with 0s before segmentation 
        dapi = np.nan_to_num(dapi, nan=0.0)
        cyto = np.nan_to_num(cyto, nan=0.0)
        if np.all(dapi == 0) or np.all(cyto == 0):
            tifffile.imwrite(output[0], np.zeros(dapi.shape, dtype = np.uint16))
            pandas.DataFrame(columns=starcall.segmentation.FILTER_TABLE_COLUMNS).to_csv(output[1], sep='\t', index=False)
        else:
            del data
            #del full_well
            debug ('diameter: ', params.diameter)
            cells = starcall.segmentation.segment_cells(
                cyto, dapi,
                method = params.method,
                diameter = params.diameter,
                gpu = use_gpu,
                use_nuclei_channel = params.use_nuclei_channel
            )

            debug ('Found', cells.max(), 'cells (prefilter)')

            #cells, fmap, rmap = skimage.segmentation.relabel_sequential(skimage.segmentation.clear_border(cells))
            cells, sizes = starcall.segmentation.filter_segmentation(cells, min_area = params.min_area, min_bbox = params.min_bbox, return_table = True)

            debug ('Found', cells.max(), 'cells (postfilter)')

            tifffile.imwrite(output[0], cells)#, compression='deflate')
            sizes.to_csv(output[1], sep='\t', index=False)


rule expand_segmentation:
    """ Expands the segmentation by a specified pixel amount, performed with skimage.segmentation.expand_labels
    """
    input:
        #cells = segmentation_dir + '{path}/{segmentation_type}_mask_unmerged.tif',
        cells = segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}_mask{downscaled}{unmatched}{grid}.tif',
    output:
        #cells = segmentation_dir + '{path}/{segmentation_type}expanded{size,\d+}_mask_unmerged.tif',
        cells = temp(segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}expanded{size,\d+}_mask{downscaled}{unmatched}{grid}.tif'),
    wildcard_constraints:
        downscaled = '|_downscaled',
    resources:
        mem_mb = lambda wildcards, input, attempt: ((5000 + size_mb(input) * 2) * attempt)
        #mem_mb = lambda wildcards, input:  size_mb(input) * 2 + 5000,
    run:
        import tifffile
        import numpy as np
        import skimage.segmentation

        size = int(wildcards.size)

        cells = tifffile.imread(input.cells)
        cells = skimage.segmentation.expand_labels(cells, size)
        tifffile.imwrite(output.cells, cells)


rule segment_cells_bases:
    """ Segments sequencing images to find cell boundaries, used to group reads and calculate cell phenotype features.
    Takes one channel as input, a nuclear channel. The cytoplasm channel is calculated using starcall.segmentation.estimate_cyto

    Params:
        nuclearchannel: The sequencing channel to perform segmentation on, should be
            an integer index or one of the sequencing channels specified in config.yaml
    """
    input:
        segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/raw.tif'
        #segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/cycle' + cycles[-1] + '/raw.tif'
    output:
        temp(segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/cellsbases{diameter}{nuclearchannel}_mask_downscaled{unmatched}{grid}.tif'),
    params:
        diameter = parse_param('diameter', config['segmentation']['diameter']),
        nuclearchannel = parse_param('nuclearchannel', config['segmentation']['channels'][0]),
        method = config['segmentation']['cells_method'],
    wildcard_constraints:
        diameter = '|_diameter\d+',
        nuclearchannel = '|_nuclearchannel' + sequencing_channel_regex,
    resources:
        mem_mb = lambda wildcards, input:  size_mb(input) * 16 + 10000,
        #cuda = 1,
    threads: 8
    run:
        import numpy as np
        import starcall.segmentation
        import tifffile
        import skimage.segmentation

        diameter = params.diameter
        nuclearchannel = channel_index(params.nuclearchannel, kind='sequencing')

        use_gpu = hasattr(resources, 'cuda') and resources.cuda == 1

        full_well = tifffile.memmap(input[0], mode='r')
        data = full_well[cycles.index(cellpose_cycle)].astype(np.float32)

        if np.all(data == 0):
            tifffile.imwrite(output[0], np.zeros(data.shape, dtype = uint16))
        else:
            dapi = data[nuclearchannel]
            #fill dapi and cytoplasm estimation channel NaNs with 0s
            dapi = np.nan_to_num(dapi, nan=0.0)
            for_starcall_seg = data[sequencing_channels_slice]
            for_starcall_seg =  np.nan_to_num(for_starcall_seg, nan=0.0)
            cyto = starcall.segmentation.estimate_cyto(for_starcall_seg)
            del data
            del full_well

            cells = starcall.segmentation.segment_cells(
                cyto, dapi,
                method = params.method,
                diameter = config['segmentation']['diameter'] * bases_scale // phenotype_scale,
                gpu=use_gpu,
            )
            #cells, fmap, rmap = skimage.segmentation.relabel_sequential(skimage.segmentation.clear_border(cells))
            cells = starcall.segmentation.filter_segmentation(cells)

            debug(f'found {cells.max()} cells ')
            tifffile.imwrite(output[0], cells)#, compression='deflate')


rule segment_nuclei_bases:
    """ Uses Stardist to segment the nuclei of cells from the sequencing
    images. Takes one channel as a nuclear channel. Outputs
    an image with integer masks for each cell.

    Params:
        nuclearchannel: The sequencing channel to perform segmentation on, should be
            an integer index or one of the sequencing channels specified in config.yaml
    """
    input:
        segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/raw.tif'
    output:
        temp(segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/nucleibases{nuclearchannel}_mask_downscaled{unmatched}{grid}.tif'),
    params:
        nuclearchannel = parse_param('nuclearchannel', config['segmentation']['channels'][0])
    wildcard_constraints:
        nuclearchannel = '|_nuclearchannel' + sequencing_channel_regex,
    resources:
        mem_mb = lambda wildcards, input:  size_mb(input) * 16 + 10000
        #cuda=1
    threads: 8
    run:
        import numpy as np
        import starcall.segmentation
        import tifffile
        import skimage.segmentation

        nuclearchannel = channel_index(params.nuclearchannel, kind='sequencing')

        full_well = tifffile.memmap(input[0], mode='r')
        data = full_well[-1]

        if np.all(data == 0):
            tifffile.imwrite(output[0], np.zeros(data.shape, dtype=uint16)) #returns all zeros 
        else:
            dapi = data[nuclearchannel]
            dapi = np.nan_to_num(dapi, nan=0.0)
            del data
            del full_well

            nuclei = starcall.segmentation.segment_nuclei(dapi)
            nuclei = starcall.segmentation.filter_segmentation(nuclei)
            debug(f'found {nuclei.max()} nuclei ')

            tifffile.imwrite(output[0], nuclei)#, compression='deflate')


rule downscale_segmentation:
    """ Rescales cell segmentation to match the scale of the sequencing images. The
    scale ratio is specified in config.yaml, with phenotype_scale and sequencing_scale.
    """
    input:
        segmentation_dir + '{path}/{segmentation_type}_mask.tif',
    output:
        temp(segmentation_dir + '{path}/{segmentation_type}_mask_downscaled.tif'),
    run:
        import tifffile
        import skimage.transform

        mask = tifffile.imread(input[0])

        if wildcards.segmentation_type.count('bases') != 0:
            tifffile.imwrite(output[0], mask)
        else:
            tifffile.imwrite(output[0], skimage.transform.rescale(mask, bases_scale/phenotype_scale, order=0))



# Cell tables also carry finer masks for the viewer (column 'mask<viewer_masks_scale>', in phenotype
# pixels). Deduplication and matching drop that column, so overlaps are still computed from the
# masks_scale masks in tabulate_cells.
viewer_masks_scale = config['segmentation'].get('viewer_masks_scale', 2)

def drop_viewer_masks(table):
    return table.drop(columns=['mask{}'.format(viewer_masks_scale)], errors='ignore')

def bases_table_section(wildcards):
    """ (well, grid_size, x, y) of the section of a tabulate_cells table, see parse_section_path """
    section = wildcards.path_nogrid + wildcards.grid + wildcards.path_nogrid2
    import re
    assert not re.search(r'_grid\d+$', section), ('tabulate_cells of a sequencing segmentation with phenotype_correction: '
            'coordinates expects a well or a grid tile, not ' + section)
    return parse_section_path(section)

def section_composite_for(section):
    well, grid_size, x, y = section
    if grid_size is None:
        return stitching_dir + well + '/composite.json'
    return stitching_dir + '{}_grid{}/grid_composite.json'.format(well, grid_size)

rule tabulate_cells:
    """ Simple information is recorded about the segmented cells, such as position, bbox.
    Also stores masks of each cell, downscaled so they take up a reasonable amount of space.
    These binary masks are packed 8 bits per byte then encoded using base85 to allow them to be stored
    in a csv file. The encoding and decoding of these masks is handled with the pandas extention 'cells'
    defined in starcall.cells
    If the input segmentation is sequencing image scale (contains '_downscaled' in the path), the bboxes
    and positions of cells is converted to phenotype scale, to ensure all cell tables are consistently
    phenotype scale. With stitching.rotation.phenotype_correction: coordinates, they are converted through
    the phenotype frame transform (phenotype_frame.json, see starcall.phenotype_frame) into the coordinates of
    the stitched phenotype image of the same section, instead of the nominal bases_scale / phenotype_scale.
    """
    input:
        cells = lambda wildcards: (
                segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}_mask{unmatched}{grid}.tif'
                if 'bases' not in wildcards.segmentation_type else
                segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}_mask_downscaled{unmatched}{grid}.tif'),
        frame = lambda wildcards: stitching_dir + bases_table_section(wildcards)[0] + '/phenotype_frame.json'
                if phenotype_coordinates and 'bases' in wildcards.segmentation_type else [],
        composite = lambda wildcards: section_composite_for(bases_table_section(wildcards))
                if phenotype_coordinates and 'bases' in wildcards.segmentation_type else [],
        #cells = segmentation_dir + '{path}/{segmentation_type}_mask.tif',
    output:
        #table = segmentation_dir + '{path}/{segmentation_type}{unmerged}.csv',
        table = segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}{unmatched}{grid}.csv',
        #table = segmentation_dir + '{path}/{segmentation_type}.csv',
    #wildcard_constraints:
        #unmerged = '_unmatched(|_grid\d+)' if config['segmentation'].get('match_masks', False) else '(|_grid\d+)',
    resources:
        #mem_mb = lambda wildcards, input: 5000 +  size_mb(input) * 1.5
        #mem_mb = lambda wildcards, input, attempt: ((5000 + size_mb(input) * 10) * attempt)
        mem_mb = lambda wildcards, input, attempt: (1000 + 1.5 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
    run:
        import numpy as np
        import tifffile
        import skimage.measure
        import starcall.sequencing
        import starcall.cells
        import pandas

        cells = tifffile.imread(input.cells)
        table = starcall.cells.make_cell_table(cells)
        masks_scale = 8
        bases = 'bases' in wildcards.segmentation_type

        table.cells.rescale_masks(masks_scale)

        # viewer masks are computed here, before the renaming below makes a table without the segmentation
        viewer_scale = viewer_masks_scale * bases_scale / phenotype_scale if bases else viewer_masks_scale
        if viewer_scale == int(viewer_scale):
            viewer_scale = int(viewer_scale)
        has_viewer_masks = table.cells.rescale_masks(viewer_scale) is not None
        if not has_viewer_masks:
            debug ('cell masks too large to store at scale', viewer_scale, 'for the viewer')

        if bases:
            newscale = (masks_scale * phenotype_scale / bases_scale)
            #masks_scale = round(newscale * bases_scale / phenotype_scale)
            debug (masks_scale, newscale)

            if input.frame:
                import constitch
                import starcall.phenotype_frame
                frame, _ = starcall.phenotype_frame.load(input.frame)
                well, grid_size, x, y = bases_table_section(wildcards)
                composite = constitch.load(input.composite, constraints=False)
                origin = composite.boxes.points1.min(axis=0)[:2] if grid_size is None else composite.boxes[x * grid_size + y].point1[:2]
                origin_pt = origin * phenotype_scale // bases_scale
                # corners of each box (pixel edges, index - 0.5) in the phenotype frame, and the box around them
                bboxes = table.cells.bboxes.astype(float)
                corners = np.stack([bboxes[:,[0,1]], bboxes[:,[0,3]], bboxes[:,[2,1]], bboxes[:,[2,3]]], axis=1)
                mapped = frame.base_to_frame(corners.reshape(-1, 2) - 0.5 + origin).reshape(corners.shape) + 0.5 - origin_pt
                table.cells.bboxes = np.concatenate([np.ceil(mapped.min(axis=1)), np.floor(mapped.max(axis=1))], axis=1).astype(int)
            else:
                table.cells.bboxes[:,:2] = np.ceil(table.cells.bboxes[:,:2] * phenotype_scale / bases_scale).astype(int)
                table.cells.bboxes[:,2:] = np.floor(table.cells.bboxes[:,2:] * phenotype_scale / bases_scale).astype(int)

            table['mask{}'.format(newscale)] = table['mask{}'.format(masks_scale)]
            table = table.drop('mask{}'.format(masks_scale), axis=1)

        viewer_column = 'mask' if viewer_scale == 1 else 'mask{}'.format(viewer_scale)
        if has_viewer_masks and viewer_column != 'mask{}'.format(viewer_masks_scale):
            table = table.rename(columns={viewer_column: 'mask{}'.format(viewer_masks_scale)})

        table.to_csv(output.table)


rule plot_cells:
    """ Plots cells using a cell table. If the cell table has cell masks saved by tabulate_cells
    the masks are used, otherwise the bounding boxes of each cell is used.
    """
    input:
        table = segmentation_dir + '{path}/{segmentation_type}{unmerged}.csv',
    output:
        plot = qc_dir + '{path}/{segmentation_type}{unmerged,(|_unmatched)(|_grid\d*)}.svg',
    run:
        import pandas
        import numpy as np
        import matplotlib.pyplot as plt
        import starcall.cells

        table = pandas.read_csv(input.table, index_col=0)

        fig, axes = plt.subplots(figsize=(25, 25))

        table.cells.plot(axes, masks=True)

        #for i in table.index:
            #x1, y1, x2, y2 = table['bbox_x1'][i], table['bbox_y1'][i], table['bbox_x2'][i], table['bbox_y2'][i]
            #axes.plot([x1, x1, x2, x2, x1], [y1, y2, y2, y1, y1], color='C{}'.format(i%10))

        fig.savefig(output.plot)


def neighboring_tiles(x, y, grid_size):
    """ The tiles before (x, y) in the grid that can overlap it, in the order deduplication checks them """
    return [(i, j) for i in range(x-1, x+1) for j in range(y-1, y+2)
            if (i * grid_size + j) < (x * grid_size + y) and i >= 0 and 0 <= j < grid_size]

def neighboring_tables(wildcards):
    x, y, grid_size = int(wildcards.x), int(wildcards.y), int(wildcards.grid_size)
    return [segmentation_dir + '{well}_grid{grid_size}/'
                 + 'tile{:02}x{:02}y'.format(i, j)
                 + '/{segmentation_type}{unmatched}_grid{grid_size}.csv' for i, j in neighboring_tiles(x, y, grid_size)]

rule find_cell_overlaps:
    """ First half of deduplication between grid tiles, see drop_duplicate_cells. For every cell of a tile, records
    whether it is closest to the center of this tile and its area, and finds its overlaps with the cells of each
    earlier neighboring tile. This doesn't depend on which cells the neighbors keep, so all tiles run in parallel.
    """
    input:
        table = segmentation_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}{unmatched}_grid{grid_size}.csv',
        edge_tables = neighboring_tables,
        composite = stitching_dir + '{well}_grid{grid_size}/grid_composite.json',
    output:
        cells = segmentation_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}{unmatched}_dedup_cells_grid{grid_size}.tsv',
        overlaps = segmentation_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}{unmatched}_dedup_overlaps_grid{grid_size}.tsv',
    resources:
        mem_mb = lambda wildcards, input, attempt: (1000 + 7.4 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
    run:
        import numpy as np
        import constitch
        import pandas
        import sklearn.neighbors
        import starcall.cells

        x, y, grid_size = int(wildcards.x), int(wildcards.y), int(wildcards.grid_size)
        index = x * grid_size + y

        composite = constitch.load(input.composite)

        # scaling from base images to phenotype
        composite.boxes.positions[:,:2] *= phenotype_scale
        composite.boxes.positions[:,:2] //= bases_scale
        composite.boxes.sizes[:,:2] *= phenotype_scale
        composite.boxes.sizes[:,:2] //= bases_scale

        # move boxes to be relative to this table
        composite.boxes.positions -= composite.boxes[index].position

        table = drop_viewer_masks(pandas.read_csv(input.table, index_col=0))
        cells = pandas.DataFrame(dict(cell=[], center=[], area=[]))
        overlaps = pandas.DataFrame(dict(neighbor=[], cell=[], other_cell=[], area=[]))

        if len(table.index) != 0:
            neighbors = sklearn.neighbors.NearestNeighbors(n_neighbors=1).fit(composite.boxes.centers)
            distances, indices = neighbors.kneighbors(table.cells.centers)
            cells = pandas.DataFrame(dict(cell=table.index, center=indices[:,0] == index,
                    area=[cell.area() for cell in table.cells]))

            all_overlaps = [overlaps]
            for (i, j), path in zip(neighboring_tiles(x, y, grid_size), input.edge_tables):
                cur_table = drop_viewer_masks(pandas.read_csv(path, index_col=0))
                cur_index = i * grid_size + j

                cur_table['bbox_x1'] += composite.boxes[cur_index].position[0]
                cur_table['bbox_y1'] += composite.boxes[cur_index].position[1]
                cur_table['bbox_x2'] += composite.boxes[cur_index].position[0]
                cur_table['bbox_y2'] += composite.boxes[cur_index].position[1]

                # all of the neighbor's cells, a superset of the ones it keeps; drop_duplicate_cells filters the
                # pairs. Overlapping pairs and their areas don't depend on the other cells in the tables
                overlapping_cells = table.cells.intersecting_cells(cur_table)
                # with no overlaps the table doesn't have the (cell, other cell) multiindex
                if len(overlapping_cells.index) == 0:
                    continue
                all_overlaps.append(pandas.DataFrame(dict(
                    neighbor = np.full(len(overlapping_cells.index), cur_index),
                    cell = overlapping_cells.index.get_level_values(0),
                    other_cell = overlapping_cells.index.get_level_values(1),
                    area = overlapping_cells['area'].to_numpy(),
                )))
            overlaps = pandas.concat(all_overlaps, ignore_index=True)

        cells.to_csv(output.cells, sep='\t', index=False)
        overlaps.to_csv(output.overlaps, sep='\t', index=False)

def earlier_dedup_files(wildcards):
    x, y, grid_size = int(wildcards.x), int(wildcards.y), int(wildcards.grid_size)
    tiles = ['tile{:02}x{:02}y'.format(k // grid_size, k % grid_size) for k in range(x * grid_size + y + 1)]
    return dict(
        cells = [segmentation_dir + '{well}_grid{grid_size}/' + tile + '/{segmentation_type}{unmatched}_dedup_cells_grid{grid_size}.tsv' for tile in tiles],
        overlaps = [segmentation_dir + '{well}_grid{grid_size}/' + tile + '/{segmentation_type}{unmatched}_dedup_overlaps_grid{grid_size}.tsv' for tile in tiles],
    )

rule drop_duplicate_cells:
    """ Removes duplicate cells in the overlapping region between neighboring cells. Cells that are closer to the center of
    another tile in the grid are removed. Afterwards cells that overlap with cells from other tiles are removed as well. Overlap
    between cells is only checked for tiles with an index less than the current tile.

    Which cells a tile keeps depends on which cells its earlier neighbors kept, so this replays that cascade from the
    overlaps found by find_cell_overlaps for this and every earlier tile, so no tile waits on the job of the tile before it.
    """
    input:
        unpack(earlier_dedup_files),
        table = segmentation_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}{unmatched}_grid{grid_size}.csv',
    output:
        table = segmentation_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}{unmatched}.csv',
    resources:
        mem_mb = lambda wildcards, input, attempt: 1000 * (1 + 0.5 * (attempt - 1)),
    run:
        import numpy as np
        import pandas

        overlap_threshold = 0.5
        max_cell_index = 0

        # kept[k] is the set of cell labels tile k keeps
        kept = []
        for cells_path, overlaps_path in zip(input.cells, input.overlaps):
            cells = pandas.read_csv(cells_path, sep='\t')
            overlaps = pandas.read_csv(overlaps_path, sep='\t')
            keep = dict(zip(cells['cell'], cells['center']))
            areas = dict(zip(cells['cell'], cells['area']))

            # as before, the overlap with each neighbor is checked separately
            for neighbor in pandas.unique(overlaps['neighbor']):
                cur = overlaps[(overlaps['neighbor'] == neighbor) & overlaps['other_cell'].isin(kept[int(neighbor)])]
                sums = {}
                for i, area in zip(cur['cell'], cur['area']):
                    sums[i] = sums.get(i, 0) + area
                for i, total in sums.items():
                    if total > areas[i] * overlap_threshold:
                        keep[i] = False

            kept.append({cell for cell, cur_keep in keep.items() if cur_keep})

        full_table = pandas.read_csv(input.table, index_col=0)
        #if the table is empty, no deduplication is needed
        if len(full_table.index) == 0:
            full_table.to_csv(output.table)
        else:
            mask = np.array([cell in kept[-1] for cell in full_table.index])
            debug ('mask ', mask.sum(), len(full_table.index))

            table = full_table[mask]
            table = table.reset_index(names='orig_index')
            table = table.set_index(pandas.RangeIndex(max_cell_index + 1, max_cell_index + 1 + len(table.index)))

            table.to_csv(output.table)





if config['segmentation'].get('match_masks', False):
    mask_pair = config['segmentation']['match_masks']
    if mask_pair is True:
        mask_pair = ['nuclei', 'cells']
    #print ('mask_pair', mask_pair)

    rule match_cell_tables:
        """ Matches segmentations that should be labeled the same, typically cells and nuclei.
        Uses one of the segmentations as a base segmentation (normally nuclei as nuclei segmentation is more reliable),
        then the other segmentations are matched to the base segmentation. For each mask in the base segmentation
        the mask in the other segmentation with the greatest overlapping area is chosen. Any masks that don't have
        a mapping are removed

        The tables are numbered from 1, number_cell_tables then makes the cell ids unique across grid tiles.
        """
        input:
            tables = expand(segmentation_dir + '{path}/{segmentation_type}{extra_params}_unmatched.csv', segmentation_type=mask_pair, allow_missing=True),
        output:
            tables = expand(segmentation_dir + '{path}/{segmentation_type}{extra_params}_matched.csv', segmentation_type=mask_pair, allow_missing=True),
        wildcard_constraints:
            extra_params = '(|bases)(|expanded\d+)',
        params:
            filter_larger = config['segmentation'].get('filter_larger_matches', False),
            filter_smaller = config['segmentation'].get('filter_smaller_matches', False),
        resources: 
            mem_mb  = lambda wildcards, input, attempt: (1000 + 84 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
        run:
            import numpy as np
            import pandas
            import constitch
            import starcall.cells

            full_base_table = pandas.read_csv(input.tables[0], index_col=0)
            base_table = drop_viewer_masks(full_base_table)
            masks_scale = base_table.cells.best_masks_scale
            all_tables = []

            base_areas = pandas.Series([base_table.cells[i].area() for i in base_table.index], index=base_table.index)
            #base_areas = np.array([base_table.cells[i].area() for i in base_table.index])

            overlap_threshold = 0.25

            mapping = np.full((len(base_table.index), len(input.tables) - 1), -1)

            for i in range(len(input.tables) - 1):
                full_table = pandas.read_csv(input.tables[i+1], index_col=0)
                all_tables.append(full_table)
                table = drop_viewer_masks(full_table)

                if table.cells.best_masks_scale != masks_scale:
                    table = table.copy()
                    table.cells.rescale_masks(masks_scale)

                intersecting = base_table.cells.intersecting_cells(table)
                cur_mapping = np.full(len(table.index), -1)
                ratios = np.zeros(len(table.index))

                debug (intersecting)
                intersecting = intersecting.sort_values('area', ascending=False)

                debug (intersecting)
                #filter out any nuclei bigger than their cell
                areas = pandas.Series([table.cells[j].area() for j in table.index], index=table.index)
                #areas = np.array([table.cells[j].area() for j in table.index])
                cur_base_areas = base_areas.loc[intersecting.index.get_level_values(0)]
                cur_base_areas.index = intersecting.index
                cur_table_areas = areas[intersecting.index.get_level_values(1)]
                cur_table_areas.index = intersecting.index
                larger_matches = cur_base_areas > cur_table_areas

                if params.filter_larger:
                    intersecting = intersecting.loc[~larger_matches]
                if params.filter_smaller:
                    intersecting = intersecting.loc[larger_matches]

                debug (intersecting)
                best_mapping = intersecting[~intersecting.index.to_frame().duplicated(0)]
                best_mapping = best_mapping[best_mapping['area_ratio']>=overlap_threshold]
                debug (best_mapping)
                reverse_mapping = intersecting[~intersecting.index.to_frame().duplicated(1)]
                reverse_mapping = reverse_mapping[reverse_mapping['area_ratio']>=overlap_threshold]
                debug (reverse_mapping)

                full_mapping = set(best_mapping.index) & set(reverse_mapping.index)
                for j, k in full_mapping:
                    mapping[base_table.index.get_loc(j),i] = k

            mask = np.all(mapping != -1, axis=1)
            base_table = full_base_table[mask]
            mapping = mapping[mask]

            # relabeling to be sequential, number_cell_tables adds the offset for grid tiles

            if 'orig_index' not in base_table.columns:
                base_table = base_table.reset_index(names='orig_index')
            base_table = base_table.set_index(pandas.RangeIndex(1, 1 + len(base_table.index)))
            base_table.to_csv(output.tables[0])

            for i, table in enumerate(all_tables):
                table = table.loc[mapping[:,i],:]
                if 'orig_index' not in table.columns:
                    table = table.reset_index(names='orig_index')
                table = table.set_index(pandas.RangeIndex(1, 1 + len(table.index)))
                table.to_csv(output.tables[i+1])

    def earlier_matched_tables(wildcards):
        """ The matched base tables of every earlier tile in the grid, which set the first cell id of this tile """
        if '_grid' not in wildcards.path:
            return []

        groups = re.match('^(.*)_grid(\d+)/tile(\d+)x(\d+)y(.*)', wildcards.path).groups()
        path1, path2 = groups[0], groups[-1]
        grid_size, x, y = map(int, groups[1:-1])
        index = x * grid_size + y
        paths = ['{}_grid{}/tile{:02}x{:02}y{}'.format(path1, grid_size, k // grid_size, k % grid_size, path2) for k in range(index)]
        return [segmentation_dir + path + '/' + mask_pair[0] + '{extra_params}_matched.csv' for path in paths]

    rule number_cell_tables:
        """ Numbers the matched tables of a grid tile so cell ids are unique across the well: each tile continues from
        the largest id of the tile before it. Only the row counts of the earlier tiles are needed, so every tile can be
        numbered as soon as the tiles are matched.
        """
        input:
            tables = expand(segmentation_dir + '{path}/{segmentation_type}{extra_params}_matched.csv', segmentation_type=mask_pair, allow_missing=True),
            earlier_tables = earlier_matched_tables,
        output:
            tables = expand(segmentation_dir + '{path}/{segmentation_type}{extra_params}.csv', segmentation_type=mask_pair, allow_missing=True),
        wildcard_constraints:
            extra_params = '(|bases)(|expanded\d+)',
        resources:
            mem_mb = lambda wildcards, input, attempt: 1000 * (1 + 0.5 * (attempt - 1)),
        run:
            import pandas

            # the first id of tile k is the largest id of tile k-1, which is 0 if tile k-1 has no cells
            offset = 0
            for path in input.earlier_tables:
                count = len(pandas.read_csv(path, usecols=[0]).index)
                offset = offset + count if count > 0 else 0

            for in_path, out_path in zip(input.tables, output.tables):
                table = pandas.read_csv(in_path, index_col=0)
                table = table.set_index(pandas.RangeIndex(offset + 1, offset + 1 + len(table.index)))
                table.to_csv(out_path)

    ruleorder: number_cell_tables > match_cell_tables > split_grid_table

ruleorder: drop_duplicate_cells > split_grid_table


def get_segmentation_grid(wildcards):
    grid_size = int(wildcards.grid_size)
    numbers = ['{:02}'.format(i) for i in range(grid_size)]
    return expand(segmentation_dir + '{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}.csv', x=numbers, y=numbers, allow_missing=True)


# Note: if snakemake is complaining about cyclic dependency for concat_cell_tables
# or split_grid_table, its because either drop_duplicates or match_cell_tables
# is unable to run and so split_grit_table is the only job that creates the cell table
rule concat_cell_tables:
    """ Combine cell tables from grid tiles together into a single table. Because
    duplicate cells have been removed by drop_duplicate_cells, the tables can simply
    be concatenated together.
    """
    input:
        tables = get_segmentation_grid,
        composite = segmentation_dir + '{well}_grid{grid_size}/grid_composite.json',
    output:
        table = segmentation_dir + '{well}_grid{grid_size,\d+}/{segmentation_type}.csv',
    resources: 
        mem_mb = lambda wildcards, input, attempt: 1000 * (1 + 0.5 * (attempt - 1)),
    run:
        import pandas
        import numpy as np
        import constitch

        composite = constitch.load(input.composite)

        composite.boxes.positions[:,:2] *= phenotype_scale
        composite.boxes.positions[:,:2] //= bases_scale
        composite.boxes.sizes[:,:2] *= phenotype_scale
        composite.boxes.sizes[:,:2] //= bases_scale

        tables = []
        for i, path in enumerate(input.tables):
            table = pandas.read_csv(path, index_col=0)
            box = composite.boxes[i]

            table['bbox_x1'] += box.position[0]
            table['bbox_x2'] += box.position[0]
            table['bbox_y1'] += box.position[1]
            table['bbox_y2'] += box.position[1]
            table['orig_file_index'] = np.full(len(table.index), i)

            tables.append(table)

        table = pandas.concat(tables)
        table.to_csv(output.table)


### Merging then resplitting cell segmentation


def stitch_segmentation_section(image_paths, composite, section_box, table, phenotype=True):
    import constitch
    import numpy as np
    import tifffile
    import pandas

    if type(composite) == str:
        composite = constitch.load(composite)

    if type(table) == str:
        table = pandas.read_csv(table, index_col=0)

    if phenotype:
        # scaling from base images to phenotype
        composite.boxes.positions[:,:2] *= phenotype_scale
        composite.boxes.positions[:,:2] //= bases_scale
        composite.boxes.sizes[:,:2] *= phenotype_scale
        composite.boxes.sizes[:,:2] //= bases_scale

    dtype = [dtype for dtype in [np.uint16, np.uint32, np.uint64] if np.iinfo(dtype).max > len(table.index) + 1][0]
    touching_indices = [i for i, box in enumerate(composite.boxes) if box.collides(section_box)]

    #composite.images = [tifffile.memmap(path, mode='r') for path in image_paths]

    composite.images = []

    table['new_index'] = np.arange(1, len(table.index) + 1)
    debug (table)
    #second_mapping = {table.index[i]: i+1 for i in range(len(table.index))}
    #debug (second_mapping)
    #debug ('59667 mapped to', second_mapping.get(59667, 0))

    for i in range(len(composite.boxes)):
        if i not in touching_indices:
            composite.images.append(np.empty((1, 1), dtype))
            continue

        image = tifffile.imread(image_paths[i])
        cur_table = table[table['orig_file_index']==i]

        #mapping_arr = np.zeros(cur_table['orig_index'].max() + 1, dtype)
        mapping_arr = np.zeros(image.max() + 1, dtype)
        for orig_cell, new_cell in zip(cur_table['orig_index'], cur_table['new_index']):
            mapping_arr[orig_cell] = new_cell
        #mapping = mapping_table[mapping_table['table_index']==i]
        #for cell, newcell in zip(mapping['cell'], mapping['new_cell']):
            #mapping_arr[cell] = second_mapping.get(newcell, 0)

        #debug (mapping_arr.shape, image.max())
        #debug (max(second_mapping.keys()), max(second_mapping.values()))
        #debug (mapping['cell'].max(), mapping['new_cell'].max())
        image = mapping_arr[image]
        debug (i, 'is 18 in image', 18 in list(np.unique(image)))
        debug (i, 'is 17 in image', 17 in list(np.unique(image)))
        composite.images.append(image)

    debug (len(composite.boxes), len(composite.images), len(image_paths))
    #merger = constitch.EfficientNearestMerger()
    merger = constitch.MaxMerger()

    full_image = composite.stitch(merger=merger, indices=touching_indices, mins=section_box.point1, maxes=section_box.point2)
    del composite

    max_label, num_unique = full_image.max(), np.unique(full_image).shape[0]
    debug ('Max label', max_label, 'Num unique', num_unique)
    #assert max_label == num_unique - 1
    if max_label != num_unique - 1:
        debug ('BIG PROBLEM cellprofiler will not like this')
        debug (set(range(max_label + 1)) - set(np.unique(full_image)))
        assert max_label == num_unique - 1

        """
        missing_index = next(iter(set(range(max_label + 1)) - set(np.unique(full_image))))
        nuclei = tifffile.imread('segmentation/tmpwell3_grid20/tile12x14y/nuclei_mask.tif')

        for index in [missing_index, 1016, 1891]:
            debug ('index', index)
            orig_index = table.index[index-1]
            xpos, ypos = int(table['bbox_x1'][orig_index]), int(table['bbox_y1'][orig_index])
            radius = 500
            section_x1, section_y1 = max(0, xpos - radius), max(0, ypos - radius)
            section = full_image[section_x1:xpos+radius,section_y1:ypos+radius]
            section2 = nuclei[section_x1:xpos+radius,section_y1:ypos+radius]
            section, section2 = section.astype(int), section2.astype(int)
            section[section==0] = -1000
            section2[section2==0] = -1000
            debug (xpos, ypos, section_x1, section_y1, section.shape)

            import matplotlib.pyplot as plt
            fig, axes = plt.subplots(nrows=2, figsize=(5, 8))
            axes[0].imshow(section)
            axes[1].imshow(section2)
            x1, y1, x2, y2 = table['bbox_x1'][orig_index], table['bbox_y1'][orig_index], table['bbox_x2'][orig_index], table['bbox_y2'][orig_index]
            x1, y1, x2, y2 = x1 - section_x1, y1 - section_y1, x2 - section_x1, y2 - section_y1
            debug (x1, y1, x2, y2)
            debug (np.unique(section[x1:x2,y1:y2]))
            debug (np.unique(section2[x1:x2,y1:y2]))
            axes[0].plot([y1, y2, y2, y1, y1], [x1, x1, x2, x2, x1])
            axes[1].plot([y1, y2, y2, y1, y1], [x1, x1, x2, x2, x1])
            fig.savefig('tmp_missing_cell{}.png'.format(index))
        """

    return full_image


unmatched = '_unmatched' if config['segmentation'].get('match_masks', False) else ''

rule relabel_segmentation:
    """ Uses a filtered and matched cells table to relabel a segmentation mask to be sequential.
    """
    input:
        image = segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}_mask{downscaled}' + unmatched + '{grid}.tif',
        table = segmentation_dir + '{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}.csv',
    output:
        image = temp('{output_dir}{path_nogrid}{grid}{path_nogrid2}/{segmentation_type}_mask{downscaled,|_downscaled}.tif'),
    resources:
        mem_mb = lambda wildcards, input, attempt: 3000 * (1 + 0.5 * (attempt - 1)),
    run:
        import tifffile
        import pandas
        import numpy as np

        image = tifffile.imread(input.image)
        table = pandas.read_csv(input.table, index_col=0)

        dtype = [dtype for dtype in [np.uint16, np.uint32, np.uint64] if np.iinfo(dtype).max > len(table.index) + 1][0]
        mapping_arr = np.zeros(image.max() + 1, dtype)
        for i, orig_cell in enumerate(table['orig_index']):
            mapping_arr[orig_cell] = i + 1

        image = mapping_arr[image]
        tifffile.imwrite(output.image, image)

ruleorder: relabel_segmentation > stitch_tile_segmentation



segmentation_grid_size = config.get('segmentation_grid_size', 1)

def find_othertable(wildcards):
    match_pair = config['segmentation'].get('match_masks', False)
    if match_pair:
        match_pair = ['nuclei', 'cells'] if match_pair is True else match_pair
        for segtype in match_pair[1:]:
            if wildcards.segmentation_type.count(segtype) != 0:
                newtype = wildcards.segmentation_type.replace(segtype, match_pair[0])
                return ['{output_dir}{well}_grid{grid_size,\d+}/tile{x,\d+}x{y,\d+}y/' + newtype + '.csv']
    #if config['segmentation'].get('match_masks', False) and wildcards.segmentation_type.count('cells') != 0:
        #newtype = wildcards.segmentation_type.replace('cells', 'nuclei')
        #return ['{output_dir}{well}_grid{grid_size,\d+}/tile{x,\d+}x{y,\d+}y/' + newtype + '.csv']
    return []


rule split_grid_table:
    """ Creates a cell table for a grid tile from a full well cell table, including only cells that
    are closest to the given tile. This way each cell has a single tile it is included in, and there will
    be no duplicate cells when the tables are rejoined together.

    The only complication to this is when splitting tables that have been matched to each other, eg cell and nuclei
    tables. In this case it is not guaranteed that the cell and nucleus with the same label will be mapped to the
    same tile. To resolve this, only one of the matched tables is split, eg the nuclei table. Then the cell table
    is split using the same indices as the nuclei table. This is accomplished with input.othertable, which is empty
    unless the table is a type of segmentation that is matched, in which case it will be the matched table.
    """
    input:
        #table = segmentation_dir + '{well}_grid/{segmentation_type}.csv',
        table = segmentation_dir + '{well}_grid' + str(segmentation_grid_size) + '/{segmentation_type}.csv',
        composite = segmentation_dir + '{well}_grid{grid_size}/grid_composite.json',
        othertable = find_othertable,
    output:
        table = '{output_dir}{well}_grid{grid_size,\d+}/tile{x,\d+}x{y,\d+}y/{segmentation_type}.csv'
    resources:
        #mem_mb = lambda wildcards, input: 5000 +  size_mb(input) * 2
        mem_mb = lambda wildcards, input, attempt: (1000 + 43 * size_mb(input)) * (1 + 0.5 * (attempt - 1)),
    run:
        import pandas
        import numpy as np
        import constitch
        import sklearn.neighbors
        import starcall.cells

        table = pandas.read_csv(input.table, index_col=0)
        composite = constitch.load(input.composite)
        grid_size, x, y = int(wildcards.grid_size), int(wildcards.x), int(wildcards.y)
        index = x * grid_size + y

        composite.boxes.positions[:,:2] *= phenotype_scale
        composite.boxes.positions[:,:2] //= bases_scale
        composite.boxes.sizes[:,:2] *= phenotype_scale
        composite.boxes.sizes[:,:2] //= bases_scale
        box = composite.boxes[index]
        debug (table)

        if len(input.othertable) == 0:
            neighbors = sklearn.neighbors.NearestNeighbors(n_neighbors=1).fit(composite.boxes.centers)
            distances, indices = neighbors.kneighbors(table.cells.centers)
            table = table.loc[indices==index]
        else:
            othertable = pandas.read_csv(input.othertable[0], index_col=0)
            table = table.loc[othertable.index]

        table = table.copy()
        table['bbox_x1'] -= box.position[0]
        table['bbox_x2'] -= box.position[0]
        table['bbox_y1'] -= box.position[1]
        table['bbox_y2'] -= box.position[1]
        debug (table)

        table.to_csv(output.table)

def get_grid_filenames(wildcards):
    grid_size = int(wildcards.grid_size)
    numbers = ['{:02}'.format(i) for i in range(segmentation_grid_size)]
    grid = '_grid' + str(segmentation_grid_size)
    unmatched = '_unmatched' if config['segmentation'].get('match_masks', False) else ''
    return expand(segmentation_dir + '{well}' + grid
                + '/tile{x}x{y}y/{segmentation_type}_mask{downscaled}' + unmatched
                + grid + '.tif', x=numbers, y=numbers, allow_missing=True)

def get_cells_mapping2(wildcards):
    if config['segmentation'].get('match_masks', False):
        return (segmentation_dir + '{well}_grid' + str(segmentation_grid_size) + '/'
                + wildcards.segmentation_type.replace('cells', 'nuclei')
                + '_mappings.csv')
    return segmentation_dir + '{well}_grid{grid_size,\d+}/{segmentation_type}_mappings.csv'

rule stitch_tile_segmentation:
    """ Stitches segmentation masks from one grid of tiles to another grid of tiles. The main difficulty
    in this is making sure the masks are relabeled properly, ensuring the resulting mask is labeled sequentially.
    The cell table corresponding to the output segmentation is used as a key, with masks labeled according to
    the order in which they appear in the table (eg the first row will be labeled as 1, the second as 2 ...)

    Because the cell table contains a column 'orig_index' it is easy to know the label of each cell in the input masks,
    and they are relabeled before stitching.
    """
    input:
        images = get_grid_filenames,
        composite = segmentation_dir + '{well}_grid' + str(segmentation_grid_size) + '/grid_composite.json',
        #mappings = segmentation_dir + '{well}_cellgrid' + str(segmentation_grid_size) + '/{segmentation_type}_mappings.csv',
        #mappings = get_cells_mapping2,
        composite2 = stitching_dir + '{well}_grid{grid_size}/grid_composite.json',
        table = '{output_dir}{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}.csv',
    output:
        image = temp('{output_dir}{well}_grid{grid_size,\d+}/tile{x,\d+}x{y,\d+}y/{segmentation_type}_mask{downscaled,|_downscaled}.tif'),
    resources:
        mem_mb = lambda wildcards, input, attempt: 6000 * (1 + 0.5 * (attempt - 1)),
        #mem_mb = lambda wildcards, input: 5000 +  size_mb(input) * 2
    run:
        import tifffile
        import constitch

        composite = constitch.load(input.composite2)

        if wildcards.downscaled == '':
            # scaling from base images to phenotype
            composite.boxes.positions[:,:2] *= phenotype_scale
            composite.boxes.positions[:,:2] //= bases_scale
            composite.boxes.sizes[:,:2] *= phenotype_scale
            composite.boxes.sizes[:,:2] //= bases_scale

        tile_index = int(wildcards.x) * int(wildcards.grid_size) + int(wildcards.y)

        tifffile.imwrite(output.image, stitch_segmentation_section(input.images,
                input.composite, composite.boxes[tile_index], input.table, phenotype=wildcards.downscaled == ''))

"""
def get_cells_mapping3(wildcards):
    if config['segmentation'].get('match_masks', False):
        return (segmentation_dir + '{well}_grid{grid_size}/'
                + wildcards.segmentation_type.replace('cells', 'nuclei')
                + '_mappings.csv')
    return segmentation_dir + '{well}_cellgrid{grid_size,\d+}/{segmentation_type}_mappings.csv'

rule stitch_well_segmentation:
    input:
        images = get_grid_filenames,
        composite = segmentation_dir + '{well}_grid{grid_size}/grid_composite.json',
        mappings = get_cells_mapping3,
        table = '{output_dir}{well}_grid{grid_size}/{segmentation_type}.csv',
    output:
        image = '{output_dir}{well}_grid{grid_size,\d+}/{segmentation_type}_mask.tif',
    resources:
        mem_mb = lambda wildcards, input: 5000 + input.size_mb * 2
    run:
        import tifffile
        import constitch

        composite = constitch.load(input.composite)
        # scaling from base images to phenotype
        composite.boxes.positions[:,:2] *= phenotype_scale
        composite.boxes.positions[:,:2] //= bases_scale
        composite.boxes.sizes[:,:2] *= phenotype_scale
        composite.boxes.sizes[:,:2] //= bases_scale

        mins, maxes = composite.boxes.points1.min(axis=0)[:2], composite.boxes.points2.max(axis=0)[:2]

        tifffile.imwrite(output.image, stitch_segmentation_section(input.images,
                input.composite, input.mappings, constitch.BBox(point1=mins, point2=maxes), input.table))


rule stitch_tile_from_well_segmentation:
    input:
        image = segmentation_dir + '{well}_grid/{segmentation_type}_mask_unmerged.tif',
        composite = segmentation_dir + '{well}_grid{grid_size}/grid_composite.json',
        table = '{output_dir}{well}_grid{grid_size}/tile{x}x{y}y/{segmentation_type}.csv',
        full_table = segmentation_dir + '{well}_grid/{segmentation_type}_unmerged.csv',
    output:
        image = '{output_dir}{well}_grid{grid_size,\d+}/tile{x,\d+}x{y,\d+}y/{segmentation_type}_mask.tif',
    resources:
        mem_mb = lambda wildcards, input: 5000 + input.size_mb * 2
    run:
        import tifffile
        import constitch
        import numpy as np
        import pandas

        image = tifffile.memmap(input.image, mode='r')
        input_composite = constitch.Composite([image])
        table = pandas.read_csv(input.full_table, index_col=0)
        fake_mapping = pandas.DataFrame(dict(
                table_index=np.full(len(table.index), 0),
                cell=table.index, new_cell=table.index))

        composite = constitch.load(input.composite)
        # scaling from base images to phenotype
        composite.boxes.positions[:,:2] *= phenotype_scale
        composite.boxes.positions[:,:2] //= bases_scale
        composite.boxes.sizes[:,:2] *= phenotype_scale
        composite.boxes.sizes[:,:2] //= bases_scale
        tile_index = int(wildcards.x) * int(wildcards.grid_size) + int(wildcards.y)

        tifffile.imwrite(output.image, stitch_segmentation_section([input.image],
                input_composite, fake_mapping, composite.boxes[tile_index], input.table))
"""


def get_grid_size_file(wildcards):
    grid_size = config.get('segmentation_{}_grid_size'.format(wildcards.segmentation_type), segmentation_grid_size)
    if grid_size == 1:
        return segmentation_dir + '{well}/{segmentation_type}{filetype}'
    return segmentation_dir + '{well}_grid' + str(grid_size) + '/{segmentation_type}{filetype}',

rule link_merged_grid:
    input:
        get_grid_size_file,
    output:
        segmentation_dir + '{well}_grid/{segmentation_type}{filetype,.csv|_mask.tif}',
    localrule: True
    shell:
        "cp -l {input[0]} {output[0]}"

ruleorder: link_merged_grid > segment_cells
ruleorder: link_merged_grid > segment_nuclei
ruleorder: link_merged_grid > tabulate_cells



#### QC

rule make_cell_overlay:
    """ Overlays the cell segmentation boundaries onto the phenotyping images used to
    create the segmentation. Useful to make sure segmentation is working well and to
    test different parameters, such as the diameter provided to cellpose.
    """
    input:
        image = (segmentation_dir + '{path}/corrected_pt.tif'
                if config['segmentation']['use_corrected'] else
                segmentation_dir + '{path}/raw_pt.tif'),
        cells = segmentation_dir + '{path}/{segmentation_type}_mask{params}.tif',
    output:
        qc_dir + '{path}/{segmentation_type}_overlay{params}.tif',
        qc_dir + '{path}/{segmentation_type}_overlay{params}.png',
    wildcard_constraints:
        params = params_regex('diameter', 'nuclearchannel', 'cytochannel'),
    resources:
        mem_mb = lambda wildcards, input: size_mb(input) * 15 + 10000
    run:
        import numpy as np
        import tifffile
        import starcall.utils

        cells = tifffile.imread(input.cells)
        cell_borders = np.roll(cells, (1,1), axis=(0,1)) != cells
        debug (cell_borders.min(), cell_borders.max())
        cell_borders = cell_borders | (np.roll(cells, (-1,1), axis=(0,1)) != cells)
        debug (cell_borders.min(), cell_borders.max())
        cell_mask = cells != 0
        del cells

        tmp_image = tifffile.memmap(input.image, mode='r')
        debug(tmp_image.shape)
        image = np.zeros((tmp_image.shape[1] + 1, *tmp_image.shape[2:]), tmp_image.dtype)
        del tmp_image
        out_image = image[:-1]
        tifffile.imread(input.image, out=out_image.reshape(1, *out_image.shape))
        image[-1] = cell_borders * np.iinfo(image.dtype).max
        np.maximum(image[-1], cell_mask * image.dtype.type(np.iinfo(image.dtype).max // 3), out=image[-1])
        debug (image[-1].min(), image[-1].max())
        tifffile.imwrite(output[0], image)
        rgbimage = starcall.utils.to_rgb8(image)
        tifffile.imwrite(output[1], rgbimage)
