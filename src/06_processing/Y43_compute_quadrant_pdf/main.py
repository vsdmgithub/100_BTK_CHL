# %% [markdown]
'''
> __Project__    : Data assimilation with synthetic measurements of turbulent channel flow
> __Author__     : Sugan Velazhagan
> __Description__: Compute the joint PDF of u' and v' (wall units) in the region y+ in [yp_min, yp_max]
>                  to quantify Q2/Q4 event enhancement. Quadrants are bin-aligned (0 is a bin edge):
>                  Q1 (u'>0, v'>0) | Q2 (u'<0, v'>0) | Q3 (u'<0, v'<0) | Q4 (u'>0, v'<0)
>                  Instantaneous pdfs are stored at every frame, plus an optional time-averaged pdf.
'''
# %%
# ~  LOAD THE FRAMEWORK
# ~ ~~~~~~~~~~~~~~~~~~~~~
from framework import *
ts = tt.time()

# %%
#* ==========================
#* INTERIOR SLICES
#* ==========================
    # --> u (x-faces) and v (y-faces) are interpolated to the cell centers (same grid as p)
    # --> Cell centers leave 1 ghost/halo cell on either side in all three directions
yc = yu[1:-1]  #^ y of cell centers (u, w, p share these)

# %%
#* ==========================
#* SYNTHETIC MEAN PROFILE
#* ==========================
from preprocessing_operations import wall_model

    # --> Reichardt profile for Re_tau = 180 (wall distance from nearest wall)
y_wall    = np.minimum(yc, Ly - yc)
yp_wall   = y_wall / delta_nu
U_yc      = wall_model(yp_wall)  #^ U+ (wall units)

# %%
#* ==========================
#* REGION OF INTEREST
#* ==========================
    # --> y+ window from the wall, optionally restricted to one wall
mask_y = (yp_wall >= yp_min) & (yp_wall <= yp_max)
if wall_option == 'bottom':
    mask_y &= (yc <= 0.5 * Ly)
elif wall_option == 'top':
    mask_y &= (yc >  0.5 * Ly)
log.info(f"Region has {np.sum(mask_y)} y-levels: y+ from {yp_wall[mask_y].min():.2f} to {yp_wall[mask_y].max():.2f}")

# %%
#* ==========================
#* JOINT PDF BINS
#* ==========================
    # --> Symmetric edges, 0 is an edge -> every bin sits in exactly one quadrant
u_edges = np.linspace(-u_lim, u_lim, n_bu + 1)
v_edges = np.linspace(-v_lim, v_lim, n_bv + 1)
u_cen   = 0.5 * (u_edges[1:] + u_edges[:-1])
v_cen   = 0.5 * (v_edges[1:] + v_edges[:-1])
du      = u_edges[1] - u_edges[0]
dv      = v_edges[1] - v_edges[0]

# %%
# ~ COMPUTE JOINT PDF
# ~ ~~~~~~~~~~~~~~~~~~~~~
from io_operations import read_ucvcwcPres_file

def process_pdf(ind, frame):
    """
    Compute the instantaneous joint PDF of u' and v' in the region of interest.

    Returns the pdf of shape (n_bu, n_bv), normalised so that sum(pdf) * du * dv = 1
    (minus the small fraction of points outside the bin range).
    """
    #--> Read velocity field
    _, *uvwP = read_ucvcwcPres_file(root_sim, ngx, ngy, ngz, frame)

    #--> Interpolate to the cell centers (x for u, y for v), in wall units
    u = 0.5 * ( uvwP[0][1:-1, 1:-2, 1:-1] + uvwP[0][1:-1, 2:-1, 1:-1] ) / u_tau
    v = 0.5 * ( uvwP[1][1:-1, 1:-1, 1:-2] + uvwP[1][1:-1, 1:-1, 2:-1] ) / u_tau

    #--> Fluctuations
    u = u - U_yc[None, None, :]

    #--> Points in the region of interest
    u_roi = u[:, :, mask_y].ravel()
    v_roi = v[:, :, mask_y].ravel()

    #--> Joint pdf
    counts, _, _ = np.histogram2d(u_roi, v_roi, bins=[u_edges, v_edges])
    pdf = counts / (u_roi.size * du * dv)

    return ind, pdf

# %%
#~ MAIN PROCESSING LOOP
#~ ~~~~~~~~~~~~~~~~~~~~~
    #--> Process frames in parallel
ts_processing = tt.time()
results = Parallel(n_jobs=num_workers)(
    delayed(process_pdf)(ind, frame)
    for ind, frame in enumerate(tqdm(frames_DNS, desc="Processing frames"))
)

    #--> Preallocate arrays
pdf_all = np.zeros((N_frames, n_bu, n_bv))

    #--> Aggregate results
for ind, pdf in results:
    pdf_all[ind] = pdf

te_processing = tt.time()
log.info(f"PDF processing time: {te_processing - ts_processing:.2f} seconds")

# %%
#~ SAVE THE RESULTS
#~ ~~~~~~~~~~~~~~~~~~~~~
output_data = {
    # Instantaneous joint pdf
    'pdf'     : pdf_all,           # (N_frames, n_bu, n_bv) - axes: frame, u', v'

    # Metadata
    'u_edges' : u_edges,
    'v_edges' : v_edges,
    'u_cen'   : u_cen,
    'v_cen'   : v_cen,
    'frames'  : frames_DNS,
    'time_p'  : time_p,
    'n_frames': N_frames,
    'yp_min'  : yp_min,
    'yp_max'  : yp_max,
    'wall_option': wall_option,
}
if flag_output:
    np.savez(root_out + 'quadrant_pdf.npz', **output_data)

    #--> Time-averaged joint pdf (every frame has the same number of points -> plain mean)
if flag_timeAvg:
    pdf_avg = np.mean(pdf_all, axis=0)
    log.info(f"Time-averaged pdf integral: {np.sum(pdf_avg) * du * dv:.4f}")
    if flag_output:
        avg_data = {k: v for k, v in output_data.items() if k != 'pdf'}
        avg_data['pdf_avg'] = pdf_avg      # (n_bu, n_bv)
        np.savez(root_out + 'quadrant_pdf_timeAvg.npz', **avg_data)

te_total = tt.time()
log.info(" >>> Joint pdfs of u' and v' saved ")
log.info(f"Total time taken: {te_total - ts:.2f} seconds")
# %%
