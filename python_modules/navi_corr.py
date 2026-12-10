import ismrmrd
from ismrmrdtools import coils
import logging
import traceback
import numpy as np
import ctypes
import ismrmrd_server.mrdhelper as mrdhelper
import ismrmrd_server.constants as constants
from pathlib import Path
import nibabel as nib
import pandas as pd
from dipy.denoise.localpca import mppca
import os
import shutil

from common import SiemensRAW, KSPACE_LAYOUT
from grappa import grappa

# Folder for debug output files
debugFolder = "/tmp/share/debug"
dataFolder = "/tmp/share/saved_data"

def process(connection, config, mrdHeader):
    logging.info("Config: \n%s", config)

    # mrdHeader should be xml formatted MRD header, but may be a string
    # if it failed conversion earlier
    try:
        logging.info("Incoming dataset contains %d encodings", len(mrdHeader.encoding))
        logging.info("First encoding is of type '%s', with a matrix size of (%s x %s x %s) and a field of view of (%s x %s x %s)mm^3", 
            mrdHeader.encoding[0].trajectory, 
            mrdHeader.encoding[0].encodedSpace.matrixSize.x, 
            mrdHeader.encoding[0].encodedSpace.matrixSize.y, 
            mrdHeader.encoding[0].encodedSpace.matrixSize.z, 
            mrdHeader.encoding[0].encodedSpace.fieldOfView_mm.x, 
            mrdHeader.encoding[0].encodedSpace.fieldOfView_mm.y, 
            mrdHeader.encoding[0].encodedSpace.fieldOfView_mm.z)

    except:
        logging.info("Improperly formatted MRD header: \n%s", mrdHeader)

    # Continuously parse incoming data parsed from MRD messages
    try:
        raw = SiemensRAW(mrdHeader)

        # New acquisition: remove older segmentation
        shutil.rmtree(os.path.join(dataFolder, "sct_canal_mask"), ignore_errors=True)

        for item in connection:
            # ----------------------------------------------------------
            # Raw k-space data messages
            # ----------------------------------------------------------
            if isinstance(item, ismrmrd.Acquisition):
                raw.add_acq(item)
            
                # Process one repetition at the time (for now?)
                if item.is_flag_set(ismrmrd.ACQ_LAST_IN_REPETITION):
                    images = process_raw(raw, mrdHeader, use_memmap=True)
                    connection.send_image(images)
                    raw.reset_acq()

            elif item is None:
                break

            else:
                logging.error("Unsupported data type %s", type(item).__name__)

    except Exception as e:
        logging.error(traceback.format_exc())
        connection.send_logging(constants.MRD_LOGGING_ERROR, traceback.format_exc())

    finally:
        connection.send_close()

def build_reference_volume(kspace, acs_mask, nKx, nKy, nKx_recon, fov_x, fov_y, output_dir, raw, sorted_sl_indices, dz):
    """
    Reconstruct reference volume from echo 0 and save as NIfTI.
    Slices are stored in anatomical order (inf→sup) for SCT centerline detection.

    Parameters
    ----------
    kspace    : (1, 1, 1, 1, nEcho, nSlice, 1, nKy, nKx, nCoils)
    acs_mask  : same shape as kspace
    output_dir : Path — where to save the NIfTI
    raw        : SiemensRAW object — needed to extract physical slice positions

    Returns
    -------
    ref_path : Path — path to saved NIfTI, or None if failed
    """

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    ref_path = output_dir / "ref_echo0.nii.gz"

    if ref_path.exists():
        print(f"Reference volume already present : {ref_path}")
        return ref_path

    print("Building reference volume from echo 0...")

    pixel_size_x = fov_x / nKx_recon
    pixel_size_y = fov_y / nKy

    # --------------------------------------------------
    # GRAPPA RECONSTRUCTION ON ECHO 0
    # --------------------------------------------------
    kspace_ec0   = kspace[0, :, :, :, :]

    # (nSlice, nKy, nKx, nCoils)

    print(f"  kspace_sq.shape : {kspace_ec0.shape}")

    kspace_grappa = grappa_reconstruction(kspace_ec0, acs_mask)
    print(f"  kspace_grappa.shape : {kspace_grappa.shape}")

    # Restore to (rep=1, echo=1, slice, y, x, coils) for raw_to_image
    kspace_grappa = kspace_grappa[np.newaxis, np.newaxis, :, :, :, :]
    print(f"  kspace_restored.shape : {kspace_grappa.shape}")

    data = np.flip(kspace_grappa, 4) # x axis inversion
    data = reconstruct_image(data, axes=(3, 4))

    # Coil combination (RMS, coils_axis=-1)
    data = np.sqrt(np.sum(np.abs(data)**2, axis=-1))

    # Remove readout oversampling by cropping
    images = remove_oversampling(data, nKx, nKx_recon, 4)

    images = mag_images(images)
    print(f"  images.shape : {images.shape}")

    print("nKy=", nKy)
    print("nKx_recon=", nKx_recon)

    # images : (1, 1, nSlice, nKy_recon, nKx_recon)
    images_slices = images[0, 0]   # (nSlice, nKy_recon, nKx_recon)
    print(f"  images_slices.shape : {images_slices.shape}")

    # --------------------------------------------------
    # FILL ref_volume IN ANATOMICAL ORDER
    # --------------------------------------------------
    n_sorted   = len(sorted_sl_indices)
    ref_volume_full = np.zeros((n_sorted, nKx_recon, nKy), dtype=np.float32)

    for anat_idx, sl in enumerate(sorted_sl_indices):
        if sl >= images_slices.shape[0]:
            print(f"    WARNING : sl={sl} out of bounds")
            continue

        img_sl = images_slices[sl]               # (nKy_recon, nKx_recon)
        img_sl = img_sl / (img_sl.max() + 1e-8)  # normalize to [0,1]
        ref_volume_full[anat_idx] = img_sl

    # --------------------------------------------------
    # FLIP y + SIMPLE DIAGONAL AFFINE (MRINavigator.jl convention)
    # y flip : SCT expects y=0 at top (radiological convention)
    # affine : voxel sizes only, no patient orientation
    # --------------------------------------------------
    affine = np.diag([-pixel_size_x, pixel_size_y, dz, 1.0]).astype(np.float32)

    nii_full = nib.Nifti1Image(ref_volume_full.T, affine)
    nib.save(nii_full, str(ref_path))

    print(f"\nReference volume saved : {ref_path}")

    return ref_path

def compute_slice_order(acquisitions, verbose=True):
    """
    Determine the anatomical slice order based on the physical slice positions.

    Parameters
    ----------
    acquisitions (list): List of ISMRMRD acquisitions 

    Returns
    -------
    sorted_sl_indices (list): ISMRMRD slice indices sorted in anatomical order
    slice_rank (dict):  Mapping from ISMRMRD slice index to its anatomical rank.
    dz (float):  Median inter-slice spacing in millimeters.
    """

    normal = np.array(acquisitions[0].slice_dir, dtype=float)
    normal /= np.linalg.norm(normal)

    slice_positions = {}
    for acq in acquisitions:
        sl = acq.idx.slice
        if sl not in slice_positions:
            slice_positions[sl] = float(np.dot(np.array(acq.position, dtype=float), normal))

    sorted_sl_indices = sorted(slice_positions, key=slice_positions.get, reverse=True)
    slice_rank = {sl: r for r, sl in enumerate(sorted_sl_indices)}
    z = np.array([slice_positions[sl] for sl in sorted_sl_indices])
    dz = float(np.median(np.diff(z)))

    if verbose:
        print(f"\n  Anatomical slice order (normal = {np.round(normal, 3)}) :")
        for anat_idx, sl in enumerate(sorted_sl_indices):
            print(f"    anat[{anat_idx}] = ISMRMRD sl={sl}; pos={slice_positions[sl]:.2f} mm")
        print(f"  dz = {dz:.2f} mm")

    return sorted_sl_indices, slice_rank, dz

def run_sct_deepseg(output_dir, nSlice):
    """
     Segment the spinal canal with SCT deepseg on the cropped reference volume
    (ref_echo0.nii.gz) and extract the width of the spinal canal the
    segmentation.

    Parameters
    ----------
    output_dir : Path
        Directory containing ref_echo0.nii.gz.
    nKy : int
        Size of the full image in the y direction.
    nKx_recon : int
        Size of the full image in the x direction.
    nSlice : int
        Number of slices.
    CROP_SIZE : int
        Size of the cropped reference image.

    Returns
    -------
    csv_path : Path or None
        Path to the centerline CSV, or None if SCT failed.
    """
    import subprocess

    output_dir  = Path(output_dir)
    ref_path    = output_dir / "ref_echo0.nii.gz"
    seg_path = output_dir / "ref_echo0_seg.nii.gz"
    csv_path    = output_dir / "ref_echo0_centerline.csv"

    if csv_path.exists():
        print(f"Centerline CSV already present : {csv_path}")
        return csv_path

    if not ref_path.exists():
        print(f"ERROR : reference volume not found : {ref_path}")
        return None

    # sc_crop : crop around the canal before sct_deepseg
    SC_PY = "/opt/code/spinalcordtoolbox/python/envs/venv_sct/bin/python"
    SC_CROP  = "/opt/code/sc-crop/sc_crop.py"
    SC_MODEL = "/opt/code/sc-crop/model_detect_canal_sc.pt"

    crop_path     = output_dir / "ref_echo0_crop.nii.gz"
    seg_crop_path = output_dir / "ref_echo0_crop_seg.nii.gz"

    print("Running sc_crop ...")
    crop = subprocess.run(
        [SC_PY, SC_CROP,
         "--image", str(ref_path.resolve()),
         "--model", SC_MODEL,
         "--structure", "canal",
         "--margin", "20", "20", "10",          # mm : RL AP SI
         "--output-dir", str(output_dir.resolve())],
        capture_output=True, text=True,
    )
    logging.info(crop.stdout)
    logging.info(crop.stderr)

    use_crop = crop.returncode == 0 and crop_path.exists()
    if not use_crop:
        print("sc_crop failed -> running sct_deepseg on the full image")

    deepseg_in  = crop_path if use_crop else ref_path
    deepseg_out = seg_crop_path if use_crop else seg_path

    # sct_deepseg canal
    print(f"Running sct_deepseg canal ...")
    print(f"  Input  : {deepseg_in}")
    print(f"  Output : {deepseg_out}")

    env = os.environ.copy()
    env["CUDA_VISIBLE_DEVICES"] = "0"
    env["SCT_USE_GPU"] = "1"
    path_sct_binaries = "/opt/code/spinalcordtoolbox/bin"

    result = subprocess.run(
        [   os.path.join(path_sct_binaries, "sct_deepseg"),
            "canal",
            "-i", str(deepseg_in.resolve()),
            "-o", str(deepseg_out.resolve()),
        ],
        env=env,
        capture_output=True,
        text=True
    )
    logging.info(result.stdout)
    logging.info(result.stderr)

    if result.returncode != 0:
        print("SCT deepseg failed -> check SCT installation and PATH")
        return None
    # Find SCT output segmentation
    if not deepseg_out.exists():
        print(f"SCT segmentation not found : {deepseg_out}")
        return None

    # Uncrop: resample the segmentation back to ref_echo0 space
    if use_crop:
        from nibabel.processing import resample_from_to
        seg_full = resample_from_to(nib.load(deepseg_out), nib.load(ref_path), order=0)  # nearest neighbour
        nib.save(seg_full, seg_path)

    # Load segmentation
    seg_img = nib.load(seg_path)
    seg_mask = seg_img.get_fdata()

    # Check that segmentation and reference have same shape
    if seg_mask.shape != nib.load(ref_path).shape:
        print("ERROR : segmentation and reference volume shapes differ.")
        return None

    # Extract spinal canal width from segmentation
    print("\n=== Extracting spinal canal width ===")
    centerline = []

    for z in range(nSlice):

        # Binary spinal canal mask for current slice
        mask = seg_mask[:, :, z] > 0

        if not np.any(mask):
            print(f"  WARNING : no spinal canal detected at slice z={z}")
            continue

        x_coords, y_coords = np.where(mask)

        # Bounding box of the segmented spinal canal along x
        x_min = np.min(x_coords)
        x_max = np.max(x_coords)

        # Center and maximal width along x
        x_center = (x_min + x_max) / 2
        x_width = x_max - x_min

        # Keep y center for the centerline CSV
        y_center = np.mean(y_coords)

        centerline.append((x_center, y_center, x_width, z))
        print(f" z={z:2d} → center_x={x_center:.1f}, width_x={x_width:.1f}")

    if len(centerline) == 0:
        print("ERROR : no spinal canal detected in segmentation.")
        return None

    # --------------------------------------------------
    # CSV — full image space
    # --------------------------------------------------
    with open(csv_path, "w") as f:
        f.write("x,y,width_x,z\n")

        for x, y, width_x, z in centerline:
            f.write(f"{x:.4f},{y:.4f},{width_x:.4f},{z}\n")

            print(
                f"  z={z:2d} → "
                f"img({x:.1f},{y:.1f})"
                f"width_x={width_x:.1f}"
            )

    print(f"\nCenterline in full image space saved : {csv_path}")

    return csv_path

def apply_nav_mask_from_centerline(S, center_x_per_slice, width_x_per_slice, nSlice, nKx, nKx_recon):
    """
    Apply spatial masks to all navigator lines around the spinal cord.
    Navigators are FFT'd to spatial domain, masked per slice, and returned masked.

     The mask center and width are determined independently for each slice
    from the spinal canal segmentation.

    Parameters
    ----------
    S (np.ndarray): Navigator k-space data with shape (shape: (rep, samples, ky, sl, coil)).
    
    center_x_per_slice (dict): the spinal cord center in image coordinates.

    width_x_per_slice (dict): the maximal spinal canal width along x in image coordinates.

    nSlice (int): Number of slices.

    nKx (int): Navigator readout size.

    nKx_recon (int): Reconstructed image size along x.
    """

    # FFT to spatial domain: one batched FFT over the samples axis
    nav_spatial = np.fft.fftshift(np.fft.fft(np.fft.ifftshift(S, axes=1), axis=1), axes=1)
   
    # Build (samples, sl) mask
    mask = np.zeros((nKx, nSlice),  dtype=np.float32)

    for sl, x_img in center_x_per_slice.items():
        # Scale the center (image coords) to navigator spatial coordinates
        x_center = int(x_img / nKx_recon * nKx)

        # Width from segmentation, converted to navigator coordinates
        width_img = width_x_per_slice[sl]
        width_nav = width_img / nKx_recon * nKx

        # Half-width around center
        half_width = int(np.ceil(width_nav / 2)) +1

        # Rectangular mask
        lo = max(0, x_center - half_width)
        hi = min(nKx, x_center + half_width)
        mask[lo:hi, sl] = 1

    # Broadcast (samples, sl) → (rep, samples, ky, sl, coil)
    nav_masked = nav_spatial * mask[None, :, None, :, None]

    return nav_masked

def process_raw(raw, mrdHeader, use_memmap=False, denoise_images=False):

    # Metadata from ISMRMRD header
    acq_metadata=SiemensRAW(mrdHeader)
    nEcho = acq_metadata.n_echo
    nSlice = acq_metadata.n_slice
    nKx = acq_metadata.n_kx
    nKy =  acq_metadata.n_ky
    nKx_recon = acq_metadata.n_kx_recon
    echo_times = np.array(acq_metadata.echo_times, dtype=np.float32) * 1e-3 
    FOV_x = acq_metadata.FOV_x
    FOV_y = acq_metadata.FOV_y
    FOV_z = acq_metadata.FOV_z

    # Metadata from acquisitions
    dt = raw.acquisitions[0].sample_time_us * 1e-6

    # Navigator echo time is not inside the header. It should be under user_int inside the ISMRMRD acquisition header but is not present when using FIRE
    # Estimate it from acquisition_time_stamp, averaged over all lines
    navigator_te = raw.estimate_nav_te() * 1e-3

    # Preprocessing acquisitions
    # First repetition will contain a noise acq. Extract it and keep it for all reps.
    if raw.noise is None:
        raw.extract_noise()

    # Remove useless acquisitions at the beginning of each rep
    raw.remove_phase_stabilization_references()

    #  Rank the slice in an anatomical order based on their physical positions
    sorted_sl_indices, slice_rank, dz = compute_slice_order(raw.acquisitions)

    # Build kspace and navigator data structure
    print("Building kspace array...")
    kspace, navigator = None, None
    if use_memmap:
        dims = raw._get_kspace_dims()
        nav_dims = raw._get_nav_dims()
        kspace = np.memmap("kspace.dat", mode='w+', dtype=np.complex64, shape=dims)
        navigator = np.memmap("navigator.dat", mode='w+', dtype=np.complex64, shape=nav_dims)
        corrected = np.memmap("corrected.dat", mode='w+', dtype=np.complex64, shape=kspace.shape)
    else:
        corrected = np.zeros_like(kspace)

    kspace, navigator, acs_mask = raw.build_kspace(kspace=kspace, navigator=navigator)

    # --------------------------------------------------
    # Build reference volume and save it under NifTi
    # TODO: Change this path to something else than workspaces
    # CENTERLINE_DIR = Path("/workspaces/siemens-fire/Icesimu_output/sct_centerline")
    CENTERLINE_DIR= os.path.join(dataFolder, "sct_canal_mask")

    ref_path = build_reference_volume(kspace, acs_mask, nKx, nKy, nKx_recon, FOV_x, FOV_y, CENTERLINE_DIR, raw, sorted_sl_indices, dz)
    print(f"Reference volume ready : {ref_path}")
    print("SCT centerline detection will now be run on this volume.")

    # Run SCT centerline detection — results saved to CENTERLINE_DIR for inspection
    csv_path = run_sct_deepseg(CENTERLINE_DIR, nSlice)

    if csv_path is not None:
        print(f"Centerline detection successful : {csv_path}")
    else:
        print(f"Centerline detection failed — continuing without masking")

    # --------------------------------------------------
    # LOAD CENTERLINE CSV -- WIDHT MASK
    # --------------------------------------------------
    center_x_per_slice = {}
    width_x_per_slice = {}

    if csv_path is not None:
        df_cl = pd.read_csv(csv_path)
        center_x_per_slice = {int(row["z"]): float(row["x"]) for _, row in df_cl.iterrows()}
        width_x_per_slice = {int(row["z"]): float(row["width_x"]) for _, row in df_cl.iterrows()}

        print(f"Centerline loaded : {len(center_x_per_slice)} slices")
        print(f"Width loaded      : {len(width_x_per_slice)} slices")
        use_mask = True
    else:
        print("No centerline — using full navigator line")
        use_mask = False

    # --------------------------------------------------
    # NAVIGATOR PREPARATION
    # S : (rep, samples=nKx, lines=nKy, slices=nSlice, coils)
    # --------------------------------------------------
    # Axis order is derived from KSPACE_LAYOUT (source used
    # by _get_kspace_dims), so a reordering there propagates here automatically.

    navigator = np.moveaxis(np.moveaxis(navigator, 3, 1), 2, 3)
    print("navigator.shape:", navigator.shape)
    # --------------------------------------------------
    # CENTERLINE MASKING on navigator lines
    # S[rep, samples, ky, sl, coil] — samples axis = nav readout
    # apply_nav_mask_from_centerline works on (nKx,) 1D line
    # center_x_per_slice is in image coordinates (0 to nKx_recon)
    # --------------------------------------------------
    if use_mask:
        print("Applying centerline mask to navigator...")
        navigator_masked = apply_nav_mask_from_centerline(navigator, center_x_per_slice, width_x_per_slice, nSlice, nKx, nKx_recon)
        print("Centerline masking applied.")
    else:
        navigator_masked = navigator

    # --------------------------------------------------
    # PHASE EXTRACTION — unchanged from original
    # --------------------------------------------------
    print("Computing corrections...")
    field_estimates = get_field_estimates(navigator, navigator_masked, raw.noise.data.T, nSlice, navigator_te) # rad/s

    # Apply navigator correction
    print("K-Space correction...")

    chunk_size = 1.0 if not use_memmap else 0.25

    n_l, n_p = field_estimates.shape

    l_step = max(1, int(np.ceil(chunk_size * n_l)))
    p_step = max(1, int(np.ceil(chunk_size * n_p)))

    for p_start in range(0, n_p, p_step):
        p_end = min(p_start + p_step, n_p)

        for l_start in range(0, n_l, l_step):
            l_end = min(l_start + l_step, n_l)

            field_estimates_block = field_estimates[l_start:l_end, p_start:p_end]
            kspace_block = kspace[:, p_start:p_end, l_start:l_end, :, :]

            corrected[:, p_start:p_end, l_start:l_end, :, :] = kspace_correction(kspace_block, field_estimates_block, nKx, echo_times, dt)

    # Use GRAPPA to fill in missing kspace lines
    print("GRAPPA correction...")

    *leading, y, x, c = corrected.shape
    corrected = corrected.reshape(-1, y, x, c)

    # TODO: check for slicing chunks with GRAPPA
    for i in range(corrected.shape[0]):
        corrected[i, :, :, :] = grappa_reconstruction(corrected[i], acs_mask)
    corrected = corrected.reshape(*leading, y, x, c)

    print("Reconstruction...")

    n_echo, n_slice, _, _, n_coil = corrected.shape

    echo_step = max(1, int(np.ceil(chunk_size * n_echo)))
    slice_step = max(1, int(np.ceil(chunk_size * n_slice)))
    coil_step = max(1, int(np.ceil(chunk_size * n_coil)))

    for echo_start in range(0, n_echo, echo_step):
        echo_end = min(echo_start + echo_step, n_echo)
        for slice_start in range(0, n_slice, slice_step):
            slice_end = min(slice_start + slice_step, n_slice)
            for coil_start in range(0, n_coil, coil_step):
                coil_end = min(coil_start + coil_step, n_coil)

                raw_block = corrected[echo_start:echo_end, slice_start:slice_end, :, :, coil_start:coil_end]
                corrected[echo_start:echo_end, slice_start:slice_end, :, :, coil_start:coil_end] = raw_to_image(raw_block, nKx, nKx_recon)

    # Walsh coil combination
    print("  Using Inati coil combination with prewhitening...")

    images = np.zeros((n_echo, n_slice, nKy, nKx_recon), dtype=np.float32)
    for e_start in range(0, n_echo, echo_step):
        e_end = min(e_start + echo_step, n_echo)
        for s_start in range(0, n_slice, slice_step):
            s_end = min(s_start + slice_step, n_slice)
            data_chunk = corrected[e_start:e_end, s_start:s_end, ...]
            # Remove readout oversampling by cropping
            data_chunk = remove_oversampling(data_chunk, nKx, nKx_recon, 3) 

            images[e_start:e_end, s_start:s_end, :, :] = coil_combination_Inati(data_chunk, noise_data=None)

    if denoise_images:
        print("Denoising...")
        # Reshape for MPPCA : (nEcho, nRep, nSlice, nKy, nKx)
        #imgs_for_denoise = corrected[0]   # (4, 15, 384, 384) = (echo, slice, y, x)
        imgs_for_denoise = images[:, np.newaxis, :, :, :] # (4, 1, 15, 384, 384) = (echo, rep, slice, y, x)

        imgs_denoised = denoise_mppca(imgs_for_denoise, patch_radius=2)

        #TODO: Hmm wrong shape here I think
        # Reshape back
        images = imgs_denoised[:, 0, :, :, :][np.newaxis, :, :, :, :] # (1, 4, 15, 384, 384) = (rep, echo, slice, y, x)

    field_of_view = (ctypes.c_float(FOV_x), ctypes.c_float(FOV_y), ctypes.c_float(FOV_z))

    header_map = {}
    for acq in raw.acquisitions:
        key = (acq.idx.contrast, acq.idx.slice)
        if key not in header_map:
            header_map[key] = acq.getHead()
    acq_headers = [header_map[(c, s)] for c in range(nEcho) for s in range(nSlice)]
    ismrmrd_images = convert_to_ismrmrd_images(images, acq_headers, field_of_view, nSlice, slice_rank)
    
    print("Sending images...")
    return ismrmrd_images

def mag_images(images):
    return np.abs(images)

def convert_to_int16(data):
    return np.around(data * (2**12 - 1)/data.max()).astype(np.int16)

def convert_to_ismrmrd_images(images, acq_headers, fov, nSlice, slice_rank):
    images_out = []
    *_, y, x = images.shape
    data = convert_to_int16(images)
    for i, acq in enumerate(acq_headers):
        img = data[acq.idx.contrast, acq.idx.slice, :, :]
        rank = slice_rank[acq.idx.slice]
        ismrmrd_image = ismrmrd.Image.from_array(img, transpose=False)
        ismrmrd_image.setHead(mrdhelper.update_img_header_from_raw(ismrmrd_image.getHead(), acq))
        ismrmrd_image.field_of_view = fov
        ismrmrd_image.slice = rank   # Anatomical order
        ismrmrd_image.image_index = rank + nSlice * acq.idx.contrast + 1
        ismrmrd_image.image_series_index = acq.idx.repetition
        tmp_meta = ismrmrd.Meta()
        tmp_meta['DataRole']               = 'Image'
        tmp_meta['ImageProcessingHistory'] = ['FIRE', 'PYTHON']
        tmp_meta['Keep_image_geometry']    = 1
        ismrmrd_image.attribute_string = tmp_meta.serialize()
        images_out.append(ismrmrd_image)

        print(f"acq sl={acq.idx.slice:3d} contrast={acq.idx.contrast} rep={acq.idx.repetition}"
        f"-> slice={ismrmrd_image.slice:3d} image_index={ismrmrd_image.image_index:4d} pos={[round(p, 2) for p in ismrmrd_image.position]}")
    return images_out

def raw_to_image(raw, nKx, nKx_recon, axes=(2, 3), noise_data=None):
    # assumed shape : (repetitions, echoes, slices, y, x, coils)
    #                 (0          , 1     , 2,    , 3, 4, 5) 

    data = np.flip(raw, axis=axes) # inverser les données en x et y for some reason
    data = reconstruct_image(data, axes=axes)

    return data

def remove_oversampling(data, nKx, nKx_recon, readout_axis):
    start = (nKx - nKx_recon) // 2
    
    return data.take(np.arange(start, start+nKx_recon), axis=readout_axis)

def coil_combination_Inati(data, noise_data=None, smoothing=5, niter=3, ref_echo=0):
    """
    Coil combination using Inati iterative method with prewhitening.
    Pipeline :
        1. Prewhitening: decorrelates coil noise
        2. Inati CSM estimation: estimates sensitivity maps from image itself
        3. Sensitivity-weighted combination: optimal SNR combination

    Parameters
    ----------
    data (echo, slice, y, x, coils): complex coil images
    noise_data (nCoils, nSamples): raw.noise.data
    smoothing (int or 3-element array): smoothing kernel (z, y, x) for CSM estimation.
        Use (1, smoothing, smoothing) to disable smoothing across slices.
    niter (int): Walsh power iterations (default 3)

    Returns
    -------
    combined (rep, echo, slice, y, x): magnitude combined image
    """
    n_echo, n_slices, y, x, _ = data.shape

    # Prewhitening matrix
    if noise_data is not None:
        dmtx = coils.calculate_prewhitening(noise_data)
        print(f"  Prewhitening matrix computed: shape={np.asarray(dmtx).shape}")
    else:
        dmtx = None

    # Tous les échos : (echo, slice, y, x, coils) -> (echo, coils, slice, y, x)
    img = np.ascontiguousarray(np.moveaxis(np.asarray(data), -1, 1), dtype=np.complex64)

    if dmtx is not None:
        for e in range(n_echo):
            img[e] = coils.apply_prewhitening(img[e], dmtx)

    # Sensitivity maps estimated on the first echo only: img[ref_echo] = (coils, slice, y, x)
    coil_map, _ = coils.calculate_csm_inati_iter(
        img[ref_echo],
        smoothing=(1, smoothing, smoothing),  # pas de lissage entre coupes
        niter=niter,
        thresh=1e-3,
    )
    coil_map_conj = np.conj(coil_map).astype(np.complex64)

    # 2) Mêmes cartes appliquées à chaque écho
    combined = np.empty((n_echo, n_slices, y, x), dtype=np.float32)
    for e in range(n_echo):
        combined[e] = np.abs((img[e] * coil_map_conj).sum(axis=0))

    return combined

def reconstruct_image(kspace, axes=(2, 3)):
    # First ifftshift, because numpy assumes the DC component to be at index 0.
    # Physically, the acquisition has the DC component at its center and the high frequencies at its edges
    image = np.fft.ifftshift(kspace, axes=axes)
    # Inverse FFT to get the image
    # norm=forward doesn't scale the output by 1/n (see https://numpy.org/doc/stable/reference/routines.fft.html#normalization)
    # it's for consistency with ICE
    image = np.fft.ifft2(image, axes=axes, norm="forward")
    # Pour replacer l'objet au centre de l'image?
    image = np.fft.fftshift(image, axes=axes)

    return image

def phase_extraction(navigator, noise):
    """
    Arguments:
    navigator -- shape : (j, l, p, c) -> (samples, lines, slices, coils)
    noise     -- shape : (j, c)       -> (samples, coils)
    """

    navigator = navigator.squeeze()

    # Normalize each navigator to unit magnitude
    nav_unit = navigator / (np.abs(navigator) + 1e-8)
    # Circular mean of navigator phases over lines
    nav_ref = np.mean(nav_unit, axis=1, keepdims=True)
    # Mean reference phase
    phi_ref = np.angle(nav_ref)
    # Remove static phase
    phase_correction = (navigator * np.exp(-1j * phi_ref)).astype(np.complex64) # (samples=768, lines=384, slices=15, coils=(4,8,...))

    w = np.abs(phase_correction) / np.std(noise, axis=0)   # (768, 384, 15, coils=(4,8,...))  (TODO: check if should need to raise to power 2)
    # RuntimeWarning here because of dividing by zero
    w /= np.sum(w, axis=(0, 3), keepdims=True) # (768, 384, 15, coils=(4,8,...))
    # Replace resulting NaNs by zero
    w[np.isnan(w)] = 0.0

    phase_correction *= w
    phase_correction = np.sum(phase_correction, axis=(0, 3)) # (384, 15)  (lines, slices)

    delta_phi_mean = np.angle(np.mean(phase_correction, axis=0)) # (15,)  (slices,)

    phase_correction *= np.exp(-1j * delta_phi_mean) # (384, 15)  (lines, slices)

    phase_correction = np.angle(phase_correction) # (384, 15)  (lines, slices)

    return phase_correction

def field_conversion(nav_phases, te_nav):
    return nav_phases/te_nav    # rad/s

def get_field_estimates(navigator, navigator_masked, noise, nSlice, te_nav):
    phase_extractions= phase_extraction(navigator_masked, noise)

    def get_acquired_lines(navigator, rep=0):
        energy = np.abs(navigator[rep]).sum(axis=(0, 3))       # (nKy, nSlice)
        return np.where(energy.sum(axis=1) > 0)[0]

    rep = 0
    acquired = get_acquired_lines(navigator, rep)

    phase_extractions = unwrap_field_with_median_reference(phase_extractions, acquired, nSlice)

    # Compute and apply noise pre-whitening transform on navigator for binning
    Psi = np.cov(noise.T)
    L = np.linalg.cholesky(Psi)
    W = np.linalg.inv(L).conj().T
    nav = np.tensordot(navigator[rep], W, axes=((-1,), (0,)))

    refined = refine_unwrap_with_navigator_bins(phase_extractions, nav, acquired, nSlice, n_bins=8,)
    phase_extractions = refined 

    return field_conversion(phase_extractions, te_nav) # rad/s

def kspace_correction(raw_data, field_estimates, n_samples, echo_times, dt, out=None):
    t = np.array([(j - n_samples/2)*dt for j in range(n_samples)], dtype=np.float32) # (768,) (samples,)
    t = np.repeat(t[:, np.newaxis], echo_times.shape[0], axis=1) # (768, 4) (samples, echo)
    t += echo_times # will probably crash  # (768, 4) (samples, echo)

    demodulation = np.exp(-1j * np.einsum('lp,je->eplj', field_estimates, t)).astype(np.complex64)

    out = raw_data*demodulation[..., np.newaxis]
    return out
 
def grappa_reconstruction(kspace, acs_lines, R=2, kernel_size=(5, 5)):
    k_coils = np.moveaxis(kspace,   -1, -3)   # (nCoils, nKy, nKx)
    # Extract ACS line indices from mask
    # acs_lines[0] is boolean mask of shape (nKy,)
    # ACS lines are those where the entire ky line is non-zero
    acs_idx = np.where(acs_lines)[0]
    # Apply GRAPPA — returns (nCoils, nKy, nKx)
    func = np.vectorize(lambda k: apply_grappa(k, acs_idx, R=R, kernel_size=kernel_size), signature="(a, b, c)->(a, b, c)")
    k_filled = func(k_coils)
    # Reorder back to (nKy, nKx, nCoils)
    k_filled = np.moveaxis(k_filled, -3, -1)

    return k_filled

def apply_grappa(kspace_2d, acs_lines, R, kernel_size=(5, 5)):
    
    if R is None:
        raise ValueError("R cannot be None")

    k = np.swapaxes(kspace_2d, 1, 2).astype(np.complex64)  # (nCoil, nKx, nKy)
    calib = k[:, :, acs_lines].copy()                       # (nCoil, nKx, nACS)

    k_filled = grappa(
        data   = k,
        calib  = calib,
        R      = (1, int(R)),    # int() pour garantir le type
        kernel = kernel_size
    )

    return np.swapaxes(k_filled, 1, 2)   # (nCoil, nKy, nKx)

def denoise_mppca(images, patch_radius=2):
    """
    MPPCA denoising on multi-echo multi-rep magnitude images.
    Exploits redundancy across echoes AND repetitions.

    images (nEcho, nRep, nSlice, nKy, nKx): magnitude
    patch_radius (int): spatial patch size = (2r+1)³

    Returns
    -------
    denoised : same shape as images
    """    

    nEcho, nRep, nSlice, nKy, nKx = images.shape

    # MPPCA works on 4D volume (x, y, z, volumes)
    # Reshape to (nKy, nKx, nSlice, nEcho*nRep)
    imgs_4d = images.reshape(nEcho*nRep, nSlice, nKy, nKx)
    imgs_4d = np.moveaxis(imgs_4d, 0, -1)   # (nSlice, nKy, nKx, nVol)
    imgs_4d = np.moveaxis(imgs_4d, 0, 2)    # (nKy, nKx, nSlice, nVol)
    imgs_4d = imgs_4d.astype(np.float64)

    print(f"  MPPCA input shape : {imgs_4d.shape}")

    denoised_4d, sigma = mppca(imgs_4d, patch_radius=patch_radius,
                                return_sigma=True)

    print(f"  Estimated noise sigma : {sigma.mean():.4f}")

    # Reshape back
    denoised_4d = np.moveaxis(denoised_4d, 2, 0)   # (nSlice, nKy, nKx, nVol)
    denoised_4d = np.moveaxis(denoised_4d, -1, 0)  # (nVol, nSlice, nKy, nKx)
    denoised    = denoised_4d.reshape(nEcho, nRep, nSlice, nKy, nKx)

    return denoised

def unwrap_field_with_median_reference(field_estimates, acquired, nSlice, rep=0,
                                       n_iter=3, n_ransac=250, n_refine=2):
    """
    Temporal unwrapping using a surrogate respiratory trace (median across slices).

    For each slice, a linear relation tgt ~ a*ref + b is estimated with a
    RANSAC seed, refined on the unwrapped values, and each shot is shifted by the multiple
    of 2*pi that brings it closest to the prediction.
    """

    TWO_PI = 2 * np.pi
    P = field_estimates[acquired, :].copy()  # (ky, nSlice) -> keep only the acquired ky line
    n = acquired.size

    rng = np.random.default_rng(0)          # deterministic across runs
    slice_signs = sign_align_reference(P, nSlice)   # response sign per slice (fixed)

    for _ in range(n_iter):
        ref = np.median(slice_signs[None, :] * P, axis=1)  # P.shape=(ky, nSlice) with only the acquired ky line => dimension added to slice_signs to allow broadcasting

        for sl in range(nSlice):
            tgt = P[:, sl]  # keep the field estimate for the slice sl

            # RANSAC seed: Inliers are counted modulo 2*pi so a wrapped point still fits its
            # own branch and a correct line gathers nearly every shot while a wrong one gathers few.
            best_inliers, best_fit = -1, None
            for _ in range(n_ransac):
                idx = rng.choice(n, size=8, replace=False)
                a0, b0 = np.polyfit(ref[idx], tgt[idx], 1)  # Linear regression

                res  = tgt - (a0 * ref + b0)
                res -= TWO_PI * np.round(res / TWO_PI)  # Residual modulo 2π

                # Inlier if its residual is within π/2 of the model
                n_inliers = int((np.abs(res) < 0.5 * np.pi).sum())
                if n_inliers > best_inliers:
                    best_inliers, best_fit = n_inliers, (a0, b0)

            # refine on the unwrapped values
            a, b = best_fit
            for _ in range(n_refine):
                k_tmp = np.round((tgt - (a * ref + b)) / TWO_PI)   # Number of 2π shifts needed to bring tgt close to the model
                keep  = np.abs(tgt - k_tmp * TWO_PI - (a * ref + b)) < np.pi  # keep.dtype=bool

                a, b = np.polyfit(ref[keep], tgt[keep] - k_tmp[keep] * TWO_PI, 1)

            # Final branch assignment from the refined linear model
            k_tmp     = np.round((tgt - (a * ref + b)) / TWO_PI)
            # Final unwrapping using the refined fit
            unwrapped = tgt - k_tmp * TWO_PI
            P[:, sl] = unwrapped

    field_estimates[acquired, :] = P     
    return field_estimates

def _constrain_sign_changes(raw_signs, nSlice):
    """
    Snap a per-slice sign vector to a step function with at most 1
    sign changes across slice order. Physics prior: the field
    response to inspiration flips sign at most once across the spinal-cord FOV
    (above vs below the lungs).
    """

    best = None 
    for k in range(nSlice + 1): 
        for first in (1.0, -1.0):
            cand = np.where(np.arange(nSlice) < k, first, -first)
            agree = int((cand == raw_signs).sum())
            if best is None or agree > best[0]:
                best = (agree, cand)
    return best[1]

def sign_align_reference(P, nSlice):
    """
    Build a respiratory reference robust to sign changes in the field response
    across slices.

    A plain median across slices can cancel when some slices respond positively
    and others negatively to respiration. Here, each slice's response sign is
    estimated from the dominant eigenvector of the inter-slice correlation matrix,
    constrained to at most one sign change, and the median is computed from th
    sign-aligned slices.
    
    Parameters
    ----------
    P (nShots, nSlice): wrapped field estimates, radians.

    Returns
    -------
    signs (nSlice,): +/-1 per slice (global orientation fixed to majority +1).
    """
    C = np.nan_to_num(np.corrcoef(P.T), nan=0.0)  # Correlation matrix between each slice
    _, V = np.linalg.eigh(C)
    raw = np.sign(V[:, -1])   # V[:, -1]= # eigenvector corresponding to the largest eigenvalue
    raw[raw == 0] = 1.0

    signs = _constrain_sign_changes(raw, nSlice)
    if signs.sum() < 0:
        signs = -signs

    return signs

from sklearn.cluster import KMeans
from itertools import product

def get_navigator_bins(nav, acquired, n_bins=8, random_state=0):
    """
    Assign each acquired ky line to a respiratory bin (K-means).

    nav : (nSamples,nLines,nSlice,nCoils) for one rep, or 5D (nRep,...).
    Returns: idx (acquired.size,) cluster label for each acquired ky lines
    """

    nLines = nav.shape[1]

    # reference everything relative to the first line, and average the relative signals across coil channels
    ref = acquired[0]
    tmp = np.mean(nav * np.conj(nav[:, [ref], :, :]), axis=-1)
    # sk-learn k-means requires real-valued input, we concatenated the real and imaginary parts of the navigator
    tmp = np.concatenate((np.real(tmp), np.imag(tmp)), axis=-1)

    feats = (np.moveaxis(tmp, 1, 0).reshape(nLines, -1)[acquired])
    feats = feats - feats.mean(0, keepdims=True)

    idx = KMeans(n_bins, random_state=random_state, n_init=20).fit_predict(feats)

    return idx

def refine_unwrap_with_navigator_bins(field_unwrapped, nav, acquired, nSlice, n_bins=8, n_pass=3, anchor=True,verbose=True):
    """
    Refine an already-unwrapped field using respiratory bins from the navigator.

    1. INTRA-bin: Lines belonging to the same respiratory bin are brought to the same 2*pi branch
    using the bin median as reference.

    2. INTER-bin: The optimization is performed in the actual ky acquisition order.
    Each respiratory bin is shifted as a whole by -2*pi, 0, or +2*pi.
    We search for the combination of shifts that gives the smoothest temporal evolution
    of the phase along the ky acquisition sequence by minimizing the cost.

    3. INTER-slice: Optionally anchor each slice so its median lies on the branch nearest 0.

    Parameters
    ----------
    field_unwrapped (ndarray): Already-unwrapped field in radians (shape (nLines, nSlice))
    nav (ndarray): Navigator data for one repetition.
    nSlice (int): Number of slices.
    n_bins (int): Number of respiratory bins.
    n_pass (int): Number of intra-bin refinement passes.
    anchor (bool): Whether to apply inter-slice branch anchoring.
    verbose (bool): Whether to print correction information.

    Returns
    -------
    out (ndarray): Refined field.
    """

    TWO_PI = 2 * np.pi
    out = np.asarray(field_unwrapped, float).copy()
    # Assign each acquired ky line to a respiratory bin.
    idx = get_navigator_bins(nav, acquired, n_bins)

    while True:
        # Get all valid respiratory bin labels.
        bins = np.unique(idx)
        bin_lines = {b: acquired[idx == b] for b in bins}

        # Check that every bin contains at least 3 lines.
        if all(lines.size >= 3 for lines in bin_lines.values()):
            break

        # Reduce the number of bins and recompute the assignment.
        n_bins -= 1
        idx = get_navigator_bins(nav, acquired, n_bins)

    n_intra = np.zeros(nSlice, int)
    n_inter = np.zeros(nSlice, int)

    # ----------------------------------------------------------------------
    # 1. INTRA-BIN
    for sl in range(nSlice):
        for b in bins:
            line_idx = bin_lines[b]

            if line_idx.size < 3:
                raise ValueError( f"Respiratory bin {b} contains only {bin_lines[b].size} acquired lines; at least 3 are required.")

            for _ in range(n_pass):
                # Use the bin median as the local phase reference.
                cons = np.median(out[line_idx, sl])
                k = np.round((out[line_idx, sl] - cons) / TWO_PI)

                if not np.any(k):
                    break

                # Bring all lines onto the same 2*pi branch.
                out[line_idx, sl] -= TWO_PI * k
                n_intra[sl] += int(np.count_nonzero(k))

    # ----------------------------------------------------------------------
    # 2. INTER-BIN OPTIMIZATION

    for sl in range(nSlice):

        # Phase sequence in actual ky order
        phase = out[acquired, sl].copy()

        # --------------------------------------------------------------
        # Cost function: We use the temporal ky sequence.
        # First differences: d[i] = phase[i+1] - phase[i]
        # Second differences: dd[i] = d[i+1] - d[i]
        # This penalizes abrupt changes in the temporal dynamics rather
        # than simply forcing the phase values to be close.

        def compute_cost(shifts):

            corrected_phase = (phase + TWO_PI * shifts[idx])
            delta = np.diff(corrected_phase)

            if delta.size < 2:
                return 0.0

            second_delta = np.diff(delta)

            # Robust L1 cost
            return np.sum(np.abs(second_delta))

        # --------------------------------------------------------------
        # A global phase shift is arbitrary, so the bigger bin is choose as refernce.
        reference_bin = max(bins, key=lambda b: bin_lines[b].size)
        other_bins = [b for b in bins if b != reference_bin]

        # --------------------------------------------------------------
        # Current configuration
        current_shifts = np.zeros(bins.max() + 1, dtype=int)
        current_cost = compute_cost(current_shifts)

        # --------------------------------------------------------------
        # Search all combinations of {-1, 0, +1} shifts.
        # The variables are BIN shifts, not individual ky-line shifts.
        # Therefore if a bin is shifted, all lines belonging to that bin
        # are shifted by the same amount.

        best_shifts = current_shifts.copy()
        best_cost = current_cost

        for candidate_values in product([-1, 0, 1], repeat=len(other_bins)):
            candidate_shifts = current_shifts.copy()

            for b, k in zip(other_bins, candidate_values):
                candidate_shifts[b] = k

            cost = compute_cost(candidate_shifts)

            if cost < best_cost:
                best_cost = cost
                best_shifts = candidate_shifts.copy()

        # --------------------------------------------------------------
        # Apply only if the global cost is actually improved

        if best_cost < current_cost:
            n_corrected = 0

            for b in bins:
                k = best_shifts[b]

                if k == 0:
                    continue

                line_idx = bin_lines[b]

                out[line_idx, sl] += TWO_PI * k

                n_inter[sl] += 1
                n_corrected += 1

                if verbose:
                    print(f"Slice {sl}: corrected bin {b} by {k:+d} × 2π ")

            if verbose:
                print(f"Slice {sl}: global inter-bin optimization "
                    f"{current_cost:.2f} → {best_cost:.2f}, "
                    f"{n_corrected} bin(s) corrected")
        else:
            if verbose:
                print(f"Slice {sl}: global inter-bin optimization "
                    f"made no correction "
                    f"(cost = {current_cost:.2f})")

    # ----------------------------------------------------------------------
    # 3. INTER-SLICE
    if anchor:
        for sl in range(nSlice):
            out[acquired, sl] -= TWO_PI * np.round(np.median(out[acquired, sl]) / TWO_PI)

    if verbose:
        print(f"bins used: {len(bins)}")
        print(f"  intra-bin corrections/slice: {list(n_intra)}")
        print(f"  inter-bin ky-order corrections/slice: {list(n_inter)}")

    return out