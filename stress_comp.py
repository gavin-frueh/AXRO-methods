import numpy as np
import imaging.man as man
import imaging.analysis as alsis
from imaging.zernikemod import fitimg
import metrology

def make_radial_aperture_image(d_input, dx, radius, center_coords=None, stripnans=False, subtractmean=False):
    """
    Returns a circular image of a specified radius centered around ceter_coords.
    radius should be specified in physical units (same units as dx which is in units/pix).
    center_coords should be specified as (d_input row, d_input column). Default is to use the center of the array.
    """
    d = np.copy(d_input)
    if center_coords is None:
        center_coords = [int(d.shape[0]/2), int(d.shape[1]/2)]
    x, y = np.meshgrid(np.arange(d.shape[1]), np.arange(d.shape[0]))
    radial_positions = np.sqrt((x-center_coords[1])**2 + (y-center_coords[0])**2) * dx
    valid_locations = radial_positions < radius
    d[~valid_locations] = np.nan
    if stripnans:
        d = man.stripnans(d)
    if subtractmean:
        d -= np.nanmean(d)
    return d

def fit_defocus_to_img(d):
    """
    Takes in a 2D array d and returns a Zernike defocus (power) fit to the data and the associated defocus coefficient.
    d needs to be equal size in x and y.
    """
    fit_coeffs, defocus_fit = fitimg(d, N=135, r=np.array([2]), m=np.array([0]))
    defocus_coeff = fit_coeffs[0][0]
    return defocus_fit, defocus_coeff

def calc_ROC(d, dx, D=None, pv=None):
    """
    Calculates the radius of curvature (ROC) for defocus fit data array.
    
    d: 2D data array, square in shape (in mircrons)
    dx: pixel size of array (mm/pix)
    D: diameter of data (in meters)
    pv: peak-to-valley of the defocus fit array. If None, it will be calculated from d directly. Thus, d should
        be the Zernike defocus fit array
    Returns: the ROC (in meters)
    """
    if pv is None:
        pv = alsis.ptov(d)
    if D is None:
        D = np.shape(d)[0] * dx * 1e-3
   # print(D)
    #print(pv)
    ROC = D**2 / (8*pv*1e-6)
    return ROC

def calc_integrated_stress_from_ROC(roc, h):
    """
    Calculates the integrated stress (in Pa*m) on a Si(100) flat substrate.
    roc: radius of curvature in meters (use calc_ROC()).
    h: substrate thickness in um.
    B_100 is the biaxial modulus for Si(100).
    """
    B_100 = 1.794e11 # Pa
    h *= 1e-6 # m
    int_stress = (h**2 * B_100) / (6 * roc)
    return int_stress
    

"""
Below is the set of functions to estimate a resulting figure from a input stress
"""
def calc_ROC_from_integrated_stress(int_stress, h):
    """
    Calculates the radius of curvature in meters.
    h: substrate thickness in um.
    B_100 is the biaxial modulus for Si(100).
    """
    B_100 = 1.794e11 # Pa
    h *= 1e-6 # m
    rev_roc = (h**2 * B_100) / (6 *int_stress)
    return rev_roc

def diameter(d,dx):
    D = np.shape(d)[0] * dx * 1e-3
    return D

def calc_PV(rev_roc,D):
    pv = D**2 / (8*rev_roc*1e-6)
    return pv

def defocus_of_pv(d, pv):
    # Generate defocus_raw using the provided function
    defocus_raw,coef = fit_defocus_to_img(d)
    
    # Create a mask of non-NaN values
     
    mask = ~np.isnan(np.array(defocus_raw))
    
    if not np.any(mask):
        return defocus_raw  # Return as is if all values are NaN
    
    # Get non-NaN values
    values = defocus_raw[mask]
    
    # Calculate current median and center around 0
    current_median = np.median(values)
    centered = values - current_median
    
    # Calculate current range and scale to desired pv
    current_range = np.ptp(centered)
    if current_range == 0:  # Avoid division by zero if all values are the same
        return np.zeros_like(defocus_raw)
    
    scale_factor = pv / current_range
    scaled = centered * scale_factor
    
    # Create output array and fill in the scaled values
    defocus_scaled = np.full_like(defocus_raw, np.nan)
    defocus_scaled[mask] = scaled
    
    return defocus_scaled
    
def gererate_stress_result(d,dx,int_stress, h, out_or_away = 'out'):
    #out_or_away denotes if you want the center of the figure to be moved towards you or away from the interferometer
    #right now out makes it towards flat and away moves it away from flat I think this is a weird squared thing but it works
    if out_or_away == 'out':
        int_stress = -int_stress  
    rev_roc = calc_ROC_from_integrated_stress(int_stress, h)
    D =  diameter(d,dx)     
    pv = calc_PV(rev_roc,D)
    defocus_scaled = defocus_of_pv(d, pv)
    d_result_of_stress = d + defocus_scaled
    
    return(d_result_of_stress,dx)

# d_after,dx_after = metrology.readFlat4D_h5("C:\\Users\\gfrueh\\OneDrive - University of Iowa\\Research\\Data\\J wafer\\10-10-25_JWafer15_avg50_f3.h5")
# d_after_rad = make_radial_aperture_image(d_after, dx_after, 45,stripnans=True)
# d_res,dx_res = gererate_stress_result(d_after_rad,dx_after,71.54,525)
    