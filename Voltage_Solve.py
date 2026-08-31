import numpy as np
import pdb
import astropy.io.fits as pyfits
#import utilities.imaging.man as man
#import utilities.fourier as fourier
from scipy.optimize import fmin_slsqp
from scipy.interpolate import griddata
from scipy.integrate import simpson
import time
from numpy import matlib as npm

'''
GTF 8/17/26

This is a contraction of Kenny Buffo's optimization code into a minnimum single file. 

For full code https://github.com/kbuffo/axroOptimization
'''

def stripnans(d1,removeAll=False):
    """
    Need to fix removeAll. Likely need to remove rows/columns
    in a circular fashion until all perimeter NaNs are eliminated.
    """
    d = np.copy(d1)
    if len(np.shape(d)) == 1:
        return d[~np.isnan(d)]
    if not removeAll:
        newsize = np.shape(d)[1]
    else:
        newsize = 1
    while sum(np.isnan(d[0]))>=newsize:
        d = d[1:]
    while sum(np.isnan(d[-1]))>=newsize:
        d = d[:-1]
    if not removeAll:
        newsize = np.shape(d)[0]
    else:
        newsize = 1
    while sum(np.isnan(d[:,0]))>=newsize:
        d = d[:,1:]
    while sum(np.isnan(d[:,-1]))>=newsize:
        d = d[:,:-1]
    return d

def newGridSize(img,newshape,method='linear'):
    """
    Interpolate an image onto a new shape size
    """
    shape1 = np.shape(img)

    if shape1 == newshape:
    
        img2 = img
    else:
            x1,y1 = np.meshgrid(range(shape1[1]),range(shape1[0]))
            x2,y2 = np.meshgrid(np.linspace(0,shape1[1]-1,newshape[1]),\
                                np.linspace(0,shape1[0]-1,newshape[0]))
            img2 = griddata((x1.flatten(),y1.flatten()),img.flatten(),(x2,y2),\
                                method=method)
    return img2

def components(d,win=np.hanning):
    """Want to return Fourier components with optional window
    Application note: These components are dependent on sampling!
    This means you can *not* interpolate these components onto other
    frequency grids!
    """
    #Handle window
    if win != 1:
        if np.size(np.shape(d)) == 1: # if the data array is 1D
            window = win(np.size(d))/np.sqrt(np.mean(win(np.size(d))**2))
        else:
            win1 = win(np.shape(d)[0])
            win2 = win(np.shape(d)[1])
            window = np.outer(win1,win2)
            window = window/np.sqrt(np.mean(window**2))
    else: window = 1

    #Compute Fourier components
    return np.fft.fftn(d*window)/np.size(d)

def realPSD(d0,win=np.hanning,dx=1.,axis=None,nans=False,minpx=10):
    """This function returns the PSD of a real function
    Gets rid of zero frequency and puts all power in positive frequencies
    Returns only positive frequencies
    """
    if nans is True:
        d = stripnans(d0)
    else:
        d = d0
    if len(d) < minpx:
        return np.nan
    #Get Fourier components
    c = components(d,win=win)
    #Handle collapsing to 1D PSD if axis keyword is set
    if axis==0:
        c = c[:,0]
    elif axis==1:
        c = c[0,:]

    #Reform into PSD
    if np.size(np.shape(c)) == 2:
        f = [np.fft.fftfreq(np.shape(c)[0],d=dx)[:np.shape(c)[0]/2],\
                   np.fft.fftfreq(np.shape(c)[1],d=dx)[:np.shape(c)[1]/2]]
        c = c[:np.shape(c)[0]/2,:np.shape(c)[1]/2]
        c[0,0] = 0.
        #Handle normalization
        c = 2*c
        c[0,:] = c[0,:]/np.sqrt(2.)
        c[:,0] = c[:,0]/np.sqrt(2.)

    elif np.size(np.shape(c)) == 1:
        f = np.fft.fftfreq(np.size(c),d=dx)
        f = f[:int(np.size(c)/2)]
        c = c[:int(np.size(c)/2)]
        c[0] = 0.
        c = c*np.sqrt(2.)

    return f[1:],np.abs(c[1:])**2

def computeFreqBand(f,p,f1,f2,df,method='linear'):
    """
    Compute the power in the PSD between f1 and f2.
    f and p should be as returned by realPSD or meanPSD
    Interpolate between f1 and f2 with size df
    Then use numerical integration
    """
    newf = np.linspace(f1,f2,int((f2-f1)/df+1))
    try:
        newp = griddata(f,p/f[0],newf,method=method)
    except:
        pdb.set_trace()
    return np.sqrt(simpson(newp,x=newf))


def stripShade_from_prepared_dist_and_ifs(distp, ifsp, shadep, azweight):
    """
    Removes the shademask from a prepared distortion and IFs.
    div is either 1 or 2, and allows us to construct the original
    distortion and IF arrays based on if we included azimuthal weighting.
    """
    #Remove shadepmask
    # Covering the case with no azimuthal weighting.
    if len(distp) == len(shadep):
        ifsp = ifsp[shadep==1]
        distp = distp[shadep==1]
    # covering the case with azimuthal weighting
    elif len(distp) == 2*len(shadep):
        ifsp = np.vstack((ifsp[:len(shadep)][shadep==1],ifsp[len(shadep):][shadep==1]))
        distp = np.concatenate((distp[:len(shadep)][shadep==1],distp[len(shadep):][shadep==1]))
    else:
        print('distp not an expected length relative to the shadep -- investigation needed.')
        pdb.set_trace()

    #Remove nans
    ind = ~np.isnan(distp)
    ifs = ifsp[ind]
    distortion = distp[ind]

    return distortion, ifs

def nyquistMeritFunction(voltages, distortion, ifuncs, azweight, correctionShape, nyquist_freq=0.05):
    """
    BEST MERIT FUNCTION I'VE BEEN ABLE TO MAKE SO FAR. TAKES 5-6 MINUTES TO SOLVE A SINGLE CORRECTION.
    """
    if azweight > 0:
        div = 2
    else:
        div = 1
    corrected_map = np.dot(ifuncs,voltages)-distortion
    # get the axial slope values
    #shd_distp_axial = np.reshape(corrected_map[:int(len(corrected_map)/div)], correctionShape)
    shd_distp_axial = corrected_map
    shd_distp_axial_flatten = shd_distp_axial.flatten(order='C')
    # get the PSD of the flattened axial slope map
    axial_f, axial_c = realPSD(shd_distp_axial_flatten, win=np.hanning)
    axial_rms = computeFreqBand(axial_f, axial_c, axial_f[0], nyquist_freq, 1e-5)
    # repeat this process for the  azimuthal slope values (if any as indicated azweight)
    if azweight > 0: # If the azweight is specified, compute the azimuthal slope rms
        shd_distp_azimuth = np.reshape(corrected_map[int(len(corrected_map)/div):], correctionShape)
        shd_distp_azimuth_flatten = shd_distp_azimuth.flatten(order='C')
        azimuth_f, azimuth_c = realPSD(shd_distp_azimuth_flatten, win=np.hanning)
        azimuth_rms = computeFreqBand(azimuth_f, azimuth_c, azimuth_f[0], nyquist_freq, 1e-5)
    else:
        azimuth_rms = 0
    rms = np.sqrt(axial_rms**2+azimuth_rms**2)
    #print('axial rms: {}, azimuth rms: {:.3f}, rms: {:.3f}'.format(axial_rms, azimuth_rms, rms))
    return rms

def get_meritFunction(meritFunc):
    available_meritFuncs = ['RMS_directMeritFunction', 'nyquistMeritFunction', 'nyquistMeritFunction_reflectRows']
    if meritFunc == 'nyquistMeritFunction':
        meritFunction = nyquistMeritFunction
        meritDeriv = None
    else:
        print("Error: merit function '{}' is not defined. \
        Merit function options are {} Please check axroOpimization/niquistSolver".format(meritFunc, available_meritFuncs))
        meritFunction = None
        meritDeriv = None
    return meritFunction, meritDeriv

def nyquistOptimizer(distp, ifsp, shadep, smin=0., smax=5., bounds=None, matlab_opt=False, 
                     dx=None, azweight=0, correctionShape=None, v0=None, meritFunc='nyquistMeritFunction', nyquistFreq =0.1):
    
    """
    Cleaner implementation of optimizer. ifs and distortion should
    already be in whatever form (amplitude or slope) desired.
    IFs should have had prepareIFs already run on them.
    Units should be identical between the two.
    
    NEVER SET matlab_opt to TRUE
    """
    #Load in data
    if type(distp)==str:
        distp = pyfits.getdata(distp)
    if type(ifsp)==str:
        ifs = pyfits.getdata(ifsp)
    if type(shadep)==str:
        shadep = pyfits.getdata(shadep)

    shd_distp, shd_ifsp = stripShade_from_prepared_dist_and_ifs(distp, ifsp, shadep, azweight)
    #Handle bounds
    if bounds is None:
        bounds = []
        for i in range(np.shape(ifsp)[1]):
            bounds.append((smin,smax))
    
    default_acc = 1e-6
    default_epsilon = 1.4901161193847656e-08
    default_iter = 100

    if v0 is None:
        v0 = np.zeros(np.shape(shd_ifsp)[1])
    meritFunction, meritFunction_deriv = get_meritFunction(meritFunc)

    if matlab_opt is True:
        optv =1
    else: #Call optimizer algorithm
         optv = fmin_slsqp(meritFunction, v0,\
                           bounds=bounds, args=(shd_distp,shd_ifsp, azweight, correctionShape, nyquistFreq),\
                           iprint=4,fprime=meritFunction_deriv,iter=1000,\
                           acc=1e-10, disp=True, epsilon=default_epsilon, full_output=0)
    return optv

def prepareDist(d,dx=None,azweight=0.015,avg_slope_remove = True):
    """
    Put distortion array in format required by optimizer.
    If dx is not None, apply derivative.
    Can also be run on shademasks
    """
    #Apply derivative if necessary
    #First element of result is axial derivative
    if dx is not None:
        """
        line below returns 3D array of shape (2, j, k), where the the first
        dimension indicates axial [0] or azimuthal [1] slope, and (j, k) is the
        shape of the distortion
        """
        d = np.array(np.gradient(d,*dx))*180/np.pi*60.**2 / 1000.
        d[0] = d[0] - np.nanmean(d[0])*avg_slope_remove # subtract out mean axial slope
        d[1] = d[1] - np.nanmean(d[1])*avg_slope_remove # subtract out mean azimuth slope
        d[1] = d[1]*azweight # decreases the impact of the azimuthal slope

    # return row-connected axial slope connected with row-connected azimuthal slope
    # this is a 1D array of shape (2*j*k,)
    return d.flatten()

def prepareIFs(ifs,dx=None,azweight=.015,slp_ifs=[None,None]):
    """
    Put IF arrays in format required by optimizer.
    If dx is not None, apply derivative.
    """
    #Apply derivative if necessary
    #First element of result is axial derivative
    if dx is not None:
        """
        line below returns 4D array of shape (2, N, j, k), where the the first
        dimension indicates axial [0] or azimuthal [1] slope, N is the number
        of IFs, and (j, k) is the shape of each IF
        """
        if slp_ifs[0] is None and slp_ifs[1] is None:
            ifs = np.array(np.gradient(ifs,*dx,axis=(1,2)))*180/np.pi*60.**2 / 1000.
        else:
            ifs = np.stack(slp_ifs, axis=0)
            print('stacked ifs shape:', ifs.shape)
        ifs[1] = ifs[1]*azweight # decreases the impact of the azimuthal slope
        ifs = ifs.transpose(1,0,2,3) # changes 4D array shape to be (N, 2, j, k)
        sha = np.shape(ifs)
        for i in range(sha[0]): # subtracts the mean value from each IF
            for j in range(sha[1]):
                ifs[i,j] = ifs[i,j] - np.nanmean(ifs[i,j])
        ifs = ifs.reshape((sha[0],sha[1]*sha[2]*sha[3])) # changes IF array shape to be (N, 2*j*k)
    else:
        #ifs = ifs.transpose(1,2,0)
        sha = np.shape(ifs)
        for i in range(sha[0]):
            ifs[i] = ifs[i] - np.nanmean(ifs[i])
        ifs = ifs.reshape((sha[0],sha[1]*sha[2]))
    #print('ifs shape before final transpose:', ifs.shape)
    # changes IF array shape to be (2*j*k, N)
    # Each column is a row-connected axial slope connected with row-connected
    # azimuthal slope for a single IF.
    return np.transpose(ifs)

def correctDistortion(dist, ifs, shade, dx=None, azweight=.015, smax=5.,\
                      bounds=None, avg_slope_remove=True, matlab_opt=False, 
                      optimizer_function=nyquistOptimizer, meritFunc='nyquistMeritFunction',
                      correctionShape=None, v0=None, slp_ifs=[None,None], nyquistFreq=0.1):
    """
    Wrapper function to apply and evaluate a correction
    on distortion data.
    Distortion and IFs are assumed to already be on the
    same grid size.
    dx should be in mm, dist and ifs should be in microns
    """
    #Make sure shapes are correct
    if not (np.shape(dist)==np.shape(ifs[0])==np.shape(shade)):
        print('Unequal shapes!')
        return None

    #Prepare arrays
    distp = prepareDist(dist,dx=dx,azweight=azweight,avg_slope_remove = avg_slope_remove)
    ifsp = prepareIFs(ifs,dx=dx,azweight=azweight, slp_ifs=slp_ifs)
    shadep = prepareDist(shade)

    #Run optimizer
    res = optimizer_function(-distp,ifsp,shadep,smax=smax,bounds=bounds,matlab_opt=matlab_opt, 
                             dx=dx, azweight=azweight, correctionShape=correctionShape, v0=v0, 
                             meritFunc=meritFunc, nyquistFreq=nyquistFreq)
    

    return res

def correctXrayTestMirror(d,ifs,shade=None,dx=None,azweight=.015,smax=5.,\
                          bounds=None,regrid_figure_change = False,avg_slope_remove = True,\
                          matlab_opt = False):
    """
    Get distortion on same grid as IFs and run correction.
    Rebin result onto original distortion grid and apply.
    dx should be on IF grid size
    """
    #Rebin to IF grid
    if d.shape != ifs[0].shape:
        d2 = newGridSize(d,np.shape(ifs[0]))
    else:
        d2 = d

    #Handle shademask
    if shade is None:
        shade = np.ones(np.shape(d2))

    #Run correction
    volt = correctDistortion(d2,ifs,shade,dx=dx,azweight=azweight,
                                smax=smax,bounds=bounds,avg_slope_remove = avg_slope_remove)
                                #matlab_opt = matlab_opt)
    # Compute the correction on the same scale as the original
    # data. This correction will need to be added to the original
    # data to yield the final corrected figure.
    ifs2 = ifs.transpose(1,2,0)
    cor2 = np.dot(ifs2,volt)

    if regrid_figure_change == True:
        cor3 = newGridSize(cor2,np.shape(d),method='linear')
        #Handle shademask
        cor2[shade==0] = np.nan
        cornan = newGridSize(cor2,np.shape(d),method='linear')
        cor3[np.isnan(cornan)] = np.nan
        fc = cor3
    else:
        #Handle shademask
        # cor2[shade==0] = np.nan
        fc = cor2

    return fc,volt

def createShadePerimeter(sh,axialFraction=0.,azFraction=0.):
    """
    Create a shademask where a fraction of the axial and
    azimuthal perimeter is blocked.
    Fraction is the fraction of blockage in each axis.
    sh is shape tuple e.g. (200,200)

    First create an array of zeros with the same shape as the
    one supplied.
    Take the number of pixels in a given dimension, multiply
    by how many the fraction supplied to get how many pixels
    will remain in the image.
    The number of pixels remaining is divided by 2 for ease of
    indexing.
    Round the number of pixels remaining to the nearest integer,
    and fill the zero array with 1's in the positions where pixels
    are kept.
    """
    arr = np.zeros(sh)
    axIndex = int(round(sh[0]*axialFraction/2))
    azIndex = int(round(sh[1]*azFraction/2))
    arr[axIndex:-axIndex,azIndex:-azIndex] = 1.
    return arr

def stripWithShade(dist,shade):
    """
    Strip shaded region from image, by inputting
    image (dist) and shademask array (shade).
    """
    output = np.copy(dist)
    output = newGridSize(dist,np.shape(shade))
    output[shade == 0] = np.nan
    return stripnans(output)

def woltparam(r0,z0):
    alpha = .25*np.arctan(r0/z0)
    thetah = 3*alpha
    thetap = alpha
    p = z0*np.tan(4*alpha)*np.tan(thetap)
    d = z0*np.tan(4*alpha)*np.tan(4*alpha-thetah)
    e = np.cos(4*alpha)*(1+np.tan(4*alpha)*np.tan(thetah))
    
    return (alpha,p,d,e)

def primfocus(r0,z0):
    alpha,p,d,e = woltparam(r0,z0)
    return z0 + 2*e**2*d/(e**2-1)

def primrad(z,r0,z0,psi=1.):
    alpha = .25*np.arctan(r0/z0)
    thetah = 2*(1+2*psi)/(1+psi) * alpha
    thetap = 2*psi/(1+psi) * alpha
    p = z0*np.tan(4*alpha)*np.tan(thetap)
    d = z0*np.tan(4*alpha)*np.tan(4*alpha-thetah)
    e = np.cos(4*alpha)*(1+np.tan(4*alpha)*np.tan(thetah))

    return np.sqrt(p**2+2*p*z+(4*e**2*p*d)/(e**2-1))

def primaryPSF(d,z,l,x0,wave,foc,R0,graze):
    """
    Calculate PSF using the equation derived by Raimondi & Spiga (2015).

    Parameters:
        d: input distortion
        z: position from the mirror (now a matrix)
        l: length of mirror
        x0: axial displacement (x0=0 => on axis)
        wave: wavelength of radiation (mm)
        foc: focal length
        R0: radius of mirror at z=f
        graze: grazing incidence angle

    !!!IMPORTANT!!!

    1) Must make sure that input distortion does NOT contain any NaNs! This should
    be handled by both eva.computeMeritFunctions and scattering.primary2DPSF.

    2) For this script to work, you must make your input z a matrix. To do this
    using axroOptimization functions, first, from numpy import matlib as npm
    then input:
    z = np.arange(np.shape(img)[0])*dx*np.cos(graze)+Z0
    z2 = npm.repmat(z,np.shape(img)[1],1)
    z3 = np.flip(z2)
    into the primary2DPSF function of the scattering module and change the
    fucntion call to:
    psf = scatter.primaryPSF(distortion,z3-Z0,length,x0,wave,foc,R0,graze)
    """
    c = complex(0.,1.) # c for complex.  c = i
    lengthsum = sum(l)
    # print('z v3:', z)
    dz = abs(z[0][0]-z[0][1])
    psf = np.zeros(len(x0))
    x2,y2 = d.shape # So as not to confuse these x and y with the geometry of the equation.
    for i in range(len(x0)):
        integrand = 0.
        d2 = np.sqrt((d-x0[i])**2 + (z+foc)**2)
        integrand = np.sum(np.exp((-2 * c * np.pi)/wave * (d2-z)) * np.sqrt(d/d2),axis=1)
        psf[i] += sum(abs(integrand)**2*np.sin(graze)*dz**2/(wave*R0*lengthsum))
    return psf


def primary2DPSF(img,dx,R0=220.,Z0=8400.,x0=np.linspace(-2.,2.,1001),\
                 wave=1.24e-6):
    """
    Create height vector and radius img based on
    radial distortion input data.
    Then pass to a F2PY scattering function to
    compute PSF over observation points.
    wavelength in mm.
    """
    #print(np.shape(img))
    #Remove NaNs if they exist
    #Create height vector
    graze = woltparam(R0,Z0)[0]
    foc = primfocus(R0,Z0)
    # z = np.arange(np.shape(img)[0])*dx*np.cos(graze)+Z0
    z = np.arange(np.shape(img)[0])*dx*np.cos(graze)+Z0 # Jeff's additions
    z2 = npm.repmat(z,np.shape(img)[1],1)
    z3 = np.flip(z2)
    #Create radial position img
    rad = primrad(z,R0,Z0)
    rad2 = np.flipud(np.transpose(np.tile(rad,(np.shape(img)[1],1))))
    distortion = np.transpose(rad2-img/1e3)
    z = z[::-1]
    #Compute length for each slice
    length = np.array([(np.sum(~np.isnan(li))-1)*dx \
                       for li in distortion],order='F')
    DR = length*np.sin(graze)
    #Integrate each slice in Fortran
    # psf = scatter.primaryPSF(distortion,z-Z0,length,x0,wave,foc,R0,graze)
    psf = primaryPSF(distortion,z3-Z0,length,x0,wave,foc,R0,graze)
    return psf

# def computeMeritFunctions(d,dx,x0=np.linspace(-1.,1.,10001),\
#                           R0 = 220.,Z0 = 8400.,wave = 1.24e-6,\
#                           renorm=True):
#     """
#     RMS axial slope
#     Axial sag
#     d in microns
#     dx value in a list: [dx]
#     wavelength in mm.
#     """
#     #Remove NaNs
#     d = stripnans(d)

#     #Compute PSF
#     primfoc = primfocus(R0,Z0) # distance to primary focus
#     # print('Distance to primary focus: {:.3f} mm'.format(primfoc))
#     dx2 = x0[1]-x0[0]
#     resa = primary2DPSF(d,dx[0],R0 = R0,Z0 = Z0,x0=x0,wave = wave)

#     #Make sure over 95% of flux falls in detector
#     integral = np.sum(resa)*dx2

#     if integral < .95:
#         print('Possible sampling problem. Integral: {:.5f}'.format(np.sum(resa)*dx2))
#         # print(str(np.sum(resa)*dx2))
#     if integral > 1.5:
#         print('Possible aliasing problem. Integral: {:.5f}'.format(np.sum(resa)*dx2))
#         # print('Possible aliasing problem')
#         # print(str(np.sum(resa)*dx2))

#     #Normalize the integral to account for some flux
#     #scattered beyond the detector
#     if renorm is True:
#         resa = resa/integral

#     cdf = np.cumsum(resa)*dx2

#     #Compute PSF merit functions
#     # Computing the rms rigorously, but not usefully.
#     #rmsPSF = np.sqrt(np.sum(resa*x0**2)*dx2-(np.sum(resa*x0)*dx2)**2)
#     # Computing the rms by assuming a Gaussian profile.
#     # E68
#     rmsPSF = x0[np.argmin(np.abs(cdf-.84))]-\
#              x0[np.argmin(np.abs(cdf-.16))]
#     # HPD
#     hpdPSF = x0[np.argmin(np.abs(cdf-.75))]-\
#              x0[np.argmin(np.abs(cdf-.25))]

#     e68 = rmsPSF/primfoc*180/np.pi*60**2 # arcsec
#     hpd = hpdPSF/primfoc*180/np.pi*60**2

#     return e68, hpd, [x0,resa]

def computeMeritFunctions(d,dx,x0=np.linspace(-1.,1.,10001),\
                          R0 = 220.,Z0 = 4998.,wave = 1.24e-6,\
                          renorm=True):
    """
    RMS axial slope
    Axial sag
    d in microns
    dx value in a list: [dx]
    wavelength in mm.
    """
    #Remove NaNs
    d = stripnans(d)

    #Compute PSF
    primfoc = primfocus(R0,Z0) # distance to primary focus
    # print('Distance to primary focus: {:.3f} mm'.format(primfoc))
    dx2 = x0[1]-x0[0]
    resa = primary2DPSF(d,dx[0],R0 = R0,Z0 = Z0,x0=x0,wave = wave)

    #Make sure over 95% of flux falls in detector
    integral = np.sum(resa)*dx2

    if integral < .95:
        print('Possible sampling problem. Integral: {:.5f}'.format(np.sum(resa)*dx2))
        # print(str(np.sum(resa)*dx2))
    if integral > 1.5:
        print('Possible aliasing problem. Integral: {:.5f}'.format(np.sum(resa)*dx2))
        # print('Possible aliasing problem')
        # print(str(np.sum(resa)*dx2))

    #Normalize the integral to account for some flux
    #scattered beyond the detector
    if renorm is True:
        resa = resa/integral

    cdf = np.cumsum(resa)*dx2

    #Compute PSF merit functions
    # Computing the rms rigorously, but not usefully.
    #rmsPSF = np.sqrt(np.sum(resa*x0**2)*dx2-(np.sum(resa*x0)*dx2)**2)
    # Computing the rms by assuming a Gaussian profile.
    # E68
    rmsPSF = x0[np.argmin(np.abs(cdf-.84))]-\
             x0[np.argmin(np.abs(cdf-.16))]
    # HPD
    hpdPSF = x0[np.argmin(np.abs(cdf-.75))]-\
             x0[np.argmin(np.abs(cdf-.25))]

    e68 = (rmsPSF/primfoc*180/np.pi*60**2)*2 # arcsec
    hpd = hpdPSF/primfoc*180/np.pi*60**2

    return e68, hpd, [x0,resa]

def convertToAxialSlopes(img,dx):
    """
    Data should be in mm. You need to multiply your
    data by 1e-3 if it's in microns.
    """
    return np.gradient(img,dx)[0]*3600*180/np.pi

def correct_distortions(dist_maps, ifs, dx, shademask=None, smax=1.0,
                        computeInitialPerformances=True, timeit=True):
    """
    Compute the optimal figure/slope change for a given input distortion(s) and calculate
    the inital and final performances of the X-ray mirror along with voltages needed for correction.

    INPUTS:
    dist_maps: A single 2D array or 3D array of unshaded distortion maps in figure space.
    ifs: 3D array of influence functions
    dx: pixel spacing value (mm/pixel)
    shademask: The shademask that will be used to strip the edges of the figures.
    smax: Sets the upperbound that independent variable can be set to during the
        minimization using sequential least squares programming.
        smax is related to the voltage that the IFs you are using were taken at. smax is the
        max scaled value relative to what the voltages the IFs were taken at.
        i.e., theoretical IFs were taken at 1 V -> smax = 10.0
                measured IFs were taken at 10 V -> smax = 1.0
    OUTPUTS:
    dist_fig_maps: A 3D array of the shaded distortion maps in figure space
    dist_slp_maps: A 3D array of the shaded distortion maps in slope space
    fig_change_maps: A 3D array of the shaded optimal figure change maps
    slope_change_maps: A 3D array of the shaded optimal slope change maps
    corrected_fig_maps: A 3D array of the corrected distortion maps in figure space
    corrected_slp_maps: A 3D array of the corrected distortion maps in slope space
    initial_performances: A list of lists that give the E68 and HPD for the shaded distortion maps
        initial_performances[i][0] and initial_performances[i][1] give the E68 and HPD for
        dist_fig_maps[i]
    final_performances: A list of lists that give the E68 and HPD for the corrected maps.
        final_performances[i][0] and final_performances[i][1] give the E68 and HPD for
        corrected_fig_maps[i]
    volts_array: A N x M array that contains the voltages needed to correct the shaded distortion maps.
        N indexes the distortion map and M indexes the cell number for that distortion map
        volts_array[i, :] is the array of volts needed to produce fig_change_maps[i] given dist_fig_maps[i]
    """
    func_start_time = time.time()
    dist_fig_maps = [] # the shaded distortion maps in figure space
    dist_slp_maps = [] # the shaded distortion maps in slope space
    # initial_performances = [] # list of performances of distortion maps
    # final_performances = [] # list of performances of corrected maps
    fig_change_maps = [] # shaded maps that show optimal figure change
    slope_change_maps = [] # shaded maps that show optimal slope change
    corrected_fig_maps = [] # shaded maps that show the corrected mirror in figure space
    corrected_slp_maps = [] # shaded maps that show the corrected mirror in slope space
    if dist_maps.ndim == 2: # check if only a single distortion map was provided
        dist_maps = newGridSize(dist_maps, (ifs.shape[1], ifs.shape[2]))
        dist_maps = dist_maps.reshape(1, dist_maps.shape[0], dist_maps.shape[1])       
    # print((1,ifs.shape[1], ifs.shape[2]))
    #     print(np.shape(dist_maps))
    #     pp = newGridSize(dist_maps, (1,ifs.shape[1], ifs.shape[2]))
    #     dist_maps = pp
        print(np.shape(dist_maps))
    else:
        print(' dist_maps before',np.shape( dist_maps))
        dist_maps_new = []
        for i in range(dist_maps.shape[0]):
            dist_maps_new.append(newGridSize(dist_maps[i],np.shape(ifs[0])))
        dist_maps = np.array(dist_maps_new)
        print(' dist_maps after',np.shape( dist_maps_new))
    if ifs.ndim == 2: # check if only a single IF was provided
        ifs = ifs.reshape(1, ifs.shape[0], ifs.shape[1])
    volts_array = np.full((dist_maps.shape[0], ifs.shape[0]), np.nan) # list of lists that show the volts associated with the optimal figure/slope change
    merits = np.full((dist_maps.shape[0], 3, 2), np.nan) # the array of E68 and HPD values

    for i in range(dist_maps.shape[0]):
        print(' dist_maps',np.shape( dist_maps))
        iter_start_time = time.time()
        print('-'*15+'Map: {}'.format(i)+'-'*15)
        
        # strip the shade from the distortion map
        if shademask is not None:
            dist_shd_map = stripWithShade(dist_maps[i], shademask)
        else:
            dist_shd_map = dist_maps[i]
            
        print('dist_shd_map',np.shape(dist_shd_map))
        # compute the inital performance of the distortion map
        if computeInitialPerformances:
            initial_performance = computeMeritFunctions(dist_shd_map, [dx])
            print('Initial E68: {:.3f} arcsec, HPD: {:.3f} arcsec'.format(initial_performance[0], initial_performance[1]))
        # compute the optimal figure change (use the unshaded dist_map in figure space)
        fig_change_map, volts = correctXrayTestMirror(dist_maps[i], ifs, shademask, [dx], azweight=0,
                                                        smax=smax, matlab_opt=False)
        # null the mean figure value in slope change map
        fig_change_map -= np.nanmean(fig_change_map)
        # compute the corrected map
        print('original dist map shape:', dist_maps[i].shape)
        print('fig_change_map shape:', fig_change_map.shape)
        
        #dist_maps = newGridSize(dist_maps[i],np.shape(fig_change_map))
        corrected_fig_map = dist_maps[i] + fig_change_map
        if shademask is not None:
            corrected_fig_shd_map = stripWithShade(corrected_fig_map, shademask)
        else:
            corrected_fig_shd_map = corrected_fig_map
        final_performance = computeMeritFunctions(corrected_fig_shd_map, [dx])
        print('Final E68: {:.3f} arcsec, HPD: {:.3f} arcsec'.format(final_performance[0], final_performance[1]))

        # strip the shade from figure maps and add them to lists:
        if shademask is not None:
            fig_shd_change_map = stripWithShade(fig_change_map, shademask)
        else:
            fig_shd_change_map = fig_change_map

        dist_fig_maps.append(dist_shd_map) # previously shaded during initial_performance
        fig_change_maps.append(fig_shd_change_map)
        corrected_fig_maps.append(corrected_fig_shd_map)

        # convert the shaded figure maps to shaded slope maps:
        dist_slp_maps.append(convertToAxialSlopes(dist_shd_map*1e-3, dx))
        slope_change_maps.append(convertToAxialSlopes(fig_shd_change_map*1e-3, dx))
        corrected_slp_maps.append(convertToAxialSlopes(corrected_fig_shd_map*1e-3, dx))

        # add the other outputs to their respective lists/array:
        if computeInitialPerformances:
            merits[i][0][0] = initial_performance[0]
            merits[i][0][1] = initial_performance[1]
        merits[i][-1][0] = final_performance[0]
        merits[i][-1][1] = final_performance[1]
        # initial_performances.append([initial_performance[0], initial_performance[1]]) # [E68, HPD]
        # final_performances.append([final_performance[0], final_performance[1]])
        volts_array[i, :] = np.array(volts)
        if timeit:
            print('Map {} time elapsed: {:.3f} min'.format(i, (time.time()-iter_start_time)/60.))

    # convert figure maps to 3D arrays
    if len(dist_fig_maps) > 1:
        dist_fig_maps = np.stack(dist_fig_maps, axis=0)
        dist_slp_maps = np.stack(dist_slp_maps, axis=0)
        fig_change_maps = np.stack(fig_change_maps, axis=0)
        slope_change_maps = np.stack(slope_change_maps, axis=0)
        corrected_fig_maps = np.stack(corrected_fig_maps, axis=0)
        corrected_slp_maps = np.stack(corrected_slp_maps, axis=0)
    else:
        dist_fig_maps = np.reshape(dist_fig_maps, (1, dist_fig_maps[0].shape[0], dist_fig_maps[0].shape[1]))
        dist_slp_maps = np.reshape(dist_slp_maps, (1, dist_slp_maps[0].shape[0], dist_slp_maps[0].shape[1]))
        fig_change_maps = np.reshape(fig_change_maps, (1, fig_change_maps[0].shape[0], fig_change_maps[0].shape[1]))
        slope_change_maps = np.reshape(slope_change_maps, (1, slope_change_maps[0].shape[0], slope_change_maps[0].shape[1]))
        corrected_fig_maps = np.reshape(corrected_fig_maps, (1, corrected_fig_maps[0].shape[0], corrected_fig_maps[0].shape[1]))
        corrected_slp_maps = np.reshape(corrected_slp_maps, (1, corrected_slp_maps[0].shape[0], corrected_slp_maps[0].shape[1]))

    if timeit:
        min_elapsed = (time.time()-func_start_time)/60.
        print('Function time elapsed: {:.3f} min = {:.3f} hours'.format(min_elapsed, min_elapsed/60.))

    return dist_fig_maps, dist_slp_maps, fig_change_maps, slope_change_maps, \
            corrected_fig_maps, corrected_slp_maps, merits, volts_array
            
def correct_distortionsHPD(dist_maps, ifs, dx, shademask=None, smax=1.0,
                        computeInitialPerformances=True, timeit=True):
    """
    Compute the optimal figure/slope change for a given input distortion(s) and calculate
    the inital and final performances of the X-ray mirror along with voltages needed for correction.

    INPUTS:
    dist_maps: A single 2D array or 3D array of unshaded distortion maps in figure space.
    ifs: 3D array of influence functions
    dx: pixel spacing value (mm/pixel)
    shademask: The shademask that will be used to strip the edges of the figures.
    smax: Sets the upperbound that independent variable can be set to during the
        minimization using sequential least squares programming.
        smax is related to the voltage that the IFs you are using were taken at. smax is the
        max scaled value relative to what the voltages the IFs were taken at.
        i.e., theoretical IFs were taken at 1 V -> smax = 10.0
                measured IFs were taken at 10 V -> smax = 1.0
    OUTPUTS:
    dist_fig_maps: A 3D array of the shaded distortion maps in figure space
    dist_slp_maps: A 3D array of the shaded distortion maps in slope space
    fig_change_maps: A 3D array of the shaded optimal figure change maps
    slope_change_maps: A 3D array of the shaded optimal slope change maps
    corrected_fig_maps: A 3D array of the corrected distortion maps in figure space
    corrected_slp_maps: A 3D array of the corrected distortion maps in slope space
    initial_performances: A list of lists that give the E68 and HPD for the shaded distortion maps
        initial_performances[i][0] and initial_performances[i][1] give the E68 and HPD for
        dist_fig_maps[i]
    final_performances: A list of lists that give the E68 and HPD for the corrected maps.
        final_performances[i][0] and final_performances[i][1] give the E68 and HPD for
        corrected_fig_maps[i]
    volts_array: A N x M array that contains the voltages needed to correct the shaded distortion maps.
        N indexes the distortion map and M indexes the cell number for that distortion map
        volts_array[i, :] is the array of volts needed to produce fig_change_maps[i] given dist_fig_maps[i]
    """
    func_start_time = time.time()
    dist_fig_maps = [] # the shaded distortion maps in figure space
    dist_slp_maps = [] # the shaded distortion maps in slope space
    # initial_performances = [] # list of performances of distortion maps
    # final_performances = [] # list of performances of corrected maps
    fig_change_maps = [] # shaded maps that show optimal figure change
    slope_change_maps = [] # shaded maps that show optimal slope change
    corrected_fig_maps = [] # shaded maps that show the corrected mirror in figure space
    corrected_slp_maps = [] # shaded maps that show the corrected mirror in slope space
    if dist_maps.ndim == 2: # check if only a single distortion map was provided
        dist_maps = dist_maps.reshape(1, dist_maps.shape[0], dist_maps.shape[1])
    if ifs.ndim == 2: # check if only a single IF was provided
        ifs = ifs.reshape(1, ifs.shape[0], ifs.shape[1])
    volts_array = np.full((dist_maps.shape[0], ifs.shape[0]), np.nan) # list of lists that show the volts associated with the optimal figure/slope change
    merits = np.full((dist_maps.shape[0], 3, 2), np.nan) # the array of E68 and HPD values

    for i in range(dist_maps.shape[0]):
        iter_start_time = time.time()
        print('-'*15+'Map: {}'.format(i)+'-'*15)
        # strip the shade from the distortion map
        if shademask is not None:
            dist_shd_map = stripWithShade(dist_maps[i], shademask)
        else:
            dist_shd_map = dist_maps[i]
        # compute the inital performance of the distortion map
        if computeInitialPerformances:
            initial_performance = computeMeritFunctions(dist_shd_map, [dx])
            print('Initial E68: {:.3f} arcsec, HPD: {:.3f} arcsec'.format(initial_performance[0], initial_performance[1]))
        # compute the optimal figure change (use the unshaded dist_map in figure space)
        fig_change_map, volts = correctXrayTestMirror(dist_maps[i], ifs, shademask, [dx], azweight=0,
                                                        smax=smax, matlab_opt=False)
        # null the mean figure value in slope change map
        fig_change_map -= np.nanmean(fig_change_map)
        # compute the corrected map
        print('original dist map shape:', dist_maps[i].shape)
        print('fig_change_map shape:', fig_change_map.shape)
        
        dist_maps = newGridSize(dist_maps[i],np.shape(fig_change_map))
        corrected_fig_map = dist_maps[i] + fig_change_map
        if shademask is not None:
            corrected_fig_shd_map = stripWithShade(corrected_fig_map, shademask)
        else:
            corrected_fig_shd_map = corrected_fig_map
        final_performance = computeMeritFunctions(corrected_fig_shd_map, [dx])
        print('Final E68: {:.3f} arcsec, HPD: {:.3f} arcsec'.format(final_performance[0], final_performance[1]))

        # strip the shade from figure maps and add them to lists:
        if shademask is not None:
            fig_shd_change_map = stripWithShade(fig_change_map, shademask)
        else:
            fig_shd_change_map = fig_change_map

        dist_fig_maps.append(dist_shd_map) # previously shaded during initial_performance
        fig_change_maps.append(fig_shd_change_map)
        corrected_fig_maps.append(corrected_fig_shd_map)

        # convert the shaded figure maps to shaded slope maps:
        dist_slp_maps.append(convertToAxialSlopes(dist_shd_map*1e-3, dx))
        slope_change_maps.append(convertToAxialSlopes(fig_shd_change_map*1e-3, dx))
        corrected_slp_maps.append(convertToAxialSlopes(corrected_fig_shd_map*1e-3, dx))

        # add the other outputs to their respective lists/array:
        if computeInitialPerformances:
            merits[i][0][0] = initial_performance[0]
            merits[i][0][1] = initial_performance[1]
        merits[i][-1][0] = final_performance[0]
        merits[i][-1][1] = final_performance[1]
        # initial_performances.append([initial_performance[0], initial_performance[1]]) # [E68, HPD]
        # final_performances.append([final_performance[0], final_performance[1]])
        volts_array[i, :] = np.array(volts)
        if timeit:
            print('Map {} time elapsed: {:.3f} min'.format(i, (time.time()-iter_start_time)/60.))

    # convert figure maps to 3D arrays
    if len(dist_fig_maps) > 1:
        dist_fig_maps = np.stack(dist_fig_maps, axis=0)
        dist_slp_maps = np.stack(dist_slp_maps, axis=0)
        fig_change_maps = np.stack(fig_change_maps, axis=0)
        slope_change_maps = np.stack(slope_change_maps, axis=0)
        corrected_fig_maps = np.stack(corrected_fig_maps, axis=0)
        corrected_slp_maps = np.stack(corrected_slp_maps, axis=0)
    else:
        dist_fig_maps = np.reshape(dist_fig_maps, (1, dist_fig_maps[0].shape[0], dist_fig_maps[0].shape[1]))
        dist_slp_maps = np.reshape(dist_slp_maps, (1, dist_slp_maps[0].shape[0], dist_slp_maps[0].shape[1]))
        fig_change_maps = np.reshape(fig_change_maps, (1, fig_change_maps[0].shape[0], fig_change_maps[0].shape[1]))
        slope_change_maps = np.reshape(slope_change_maps, (1, slope_change_maps[0].shape[0], slope_change_maps[0].shape[1]))
        corrected_fig_maps = np.reshape(corrected_fig_maps, (1, corrected_fig_maps[0].shape[0], corrected_fig_maps[0].shape[1]))
        corrected_slp_maps = np.reshape(corrected_slp_maps, (1, corrected_slp_maps[0].shape[0], corrected_slp_maps[0].shape[1]))

    if timeit:
        min_elapsed = (time.time()-func_start_time)/60.
        print('Function time elapsed: {:.3f} min = {:.3f} hours'.format(min_elapsed, min_elapsed/60.))

    return dist_fig_maps, dist_slp_maps, fig_change_maps, slope_change_maps, \
            corrected_fig_maps, corrected_slp_maps, merits, volts_array,  final_performance[1]
            
def simp_HPD(dist_map,ifs,dx):
    dist_fig_maps, dist_slp_maps, fig_change_maps, slope_change_maps, corrected_fig_maps, corrected_slp_maps, merits, volts_array,HPD=correct_distortionsHPD(dist_map, ifs, dx=dx, shademask=None, smax=1.0,computeInitialPerformances=True, timeit=True)
    
    return(HPD)
