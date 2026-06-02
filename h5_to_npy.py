import numpy as np
from scipy.interpolate import griddata
from linecache import getline
from astropy.modeling import models,fitting
import h5py

def unpackimage(data,xlim=[-1,1],ylim=[-1,1],remove=True):
    """Convert a 2D image into x,y,z coordinates.
    x will relate to 2nd index in order to correspond to abscissa in imshow
    y will relate to 1st index in order to correspond to oordinate in imshow
    if remove is True, NaNs will not be returned in the list of coordinates
    """
    x,y = np.meshgrid(np.linspace(xlim[0],xlim[1],np.shape(data)[1]),\
                   np.linspace(ylim[0],ylim[1],np.shape(data)[0]))
##    y = y.flatten()
##    x = x.flatten()

    if remove:
        ind = np.invert(np.isnan(data.flatten()))
        return x.flatten()[ind],y.flatten()[ind],data.flatten()[ind]

    return x.flatten(),y.flatten(),data.flatten()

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

def nearestNaN(arr,method='nearest'):
    """Fill the NaNs in a 2D image array with the griddata
    nearest neighbor interpolation"""
    ishape = np.shape(arr)
    #Unpack image both with and without removing NaNs
    x0,y0,z0 = unpackimage(arr,remove=False)
    x1,y1,z1 = unpackimage(arr,remove=True)

    #Interpolate onto x0,y0 grid
    newarr = griddata((x1,y1),z1,(x0,y0),method=method)

    return newarr.reshape(ishape)

def legendre2d(d,xo=2,yo=2,xl=None,yl=None):
    """
    Fit a set of 2d Legendre polynomials to a 2D array.
    The aperture is assumed to be +-1 over each dimension.
    NaNs are automatically excluded from the analysis.
    x0 = 2 fits up to quadratic in row axis
    y0 = 3 fits up to cubic in column axis
    If xl and yl are specified, only the polynomials with
    orders xl[i],yl[i] are fitted, this allows for fitting
    only specific polynomial orders.
    """
    #Define fitting algorithm
    fit_p = fitting.LinearLSQFitter()
    #Handle xl,yl
    if xl is not None and yl is not None:
        xo,yo = max(xl),max(yl)
        p_init = models.Legendre2D(xo,yo)
        #Set all variables to fixed
        for l in range(xo+1):
            for m in range(yo+1):
                key = 'c'+str(l)+'_'+str(m)
                p_init.fixed[key] = True
        #p_init.fixed = dict.fromkeys(p_init.fixed.iterkeys(),True)
        #Allow specific orders to vary
        for i in range(len(xl)):
            key = 'c'+str(xl[i])+'_'+str(yl[i])
            p_init.fixed[key] = False
    else:
        # this initializes the model with the number of coefficients
        # given, but with value 0.
        p_init = models.Legendre2D(xo,yo)

    sh = np.shape(d)
    x,y = np.meshgrid(np.linspace(-1,1,sh[1]),\
                      np.linspace(-1,1,sh[0]))
    index = ~np.isnan(d)
    p = fit_p(p_init,x[index],y[index],d[index])
    # p is the model with updated coefficeints to fit the data

    return p(x,y), p.parameters.reshape((yo+1,xo+1))

def readFlat4D_h5(h5_file, removeTipTilt=True, applyWedge=False):
    f = h5py.File(h5_file, 'r')
    meas = f['measurement0']
    # print('meas keys:', meas.keys())
    #print('genraw keys:', meas['genraw'].keys())
    # print('analyzed keys:', meas['analyzed'].keys())
    #################
    # Getting the attributes of the data directly from the .h5 file
    wedge = meas['genraw'].attrs['wedge']
    if wedge != 0.5:
        print('Error: wedge != 0.5, wedge = {}'.format(wedge))
        return None
    height_unit = meas['genraw'].attrs['height_units']
    wave = meas['genraw'].attrs['wavelength']
    xpix = meas['genraw'].attrs['xpix']
    #################
    # Processing the data as though it's a cylinder.
    raw_data = np.array(meas['genraw']['data'])
    # Apply the wedge factor.
    #if applyWedge:
    #    raw_data *= wedge
    # Removing the absurdly large value defaulted to for bad data and replacing it with a NaN.
    raw_data[raw_data > 1e10] = np.nan
    # Then stripping that bad data flagged as nans from the perimeter.
    data = stripnans(raw_data)
    # Set the average surface to zero (i.e., remove piston)
    data -= np.nanmean(data)
    if removeTipTilt:
        # Remove tip from data
        data -= legendre2d(data, xo=0, yo=1)[0]
        # Remove tilt from data
        data -= legendre2d(data, xo=1, yo=0)[0]
    # Apply unit transformation converting data to microns.
    height_unit = height_unit.decode('UTF-8')
    # print('height unit:', height_unit)
    if height_unit == 'wv':
        wavelength = float(wave[:-3])
        data *= wavelength/1000
    if height_unit == 'nm':
        data /= 1000
    # Apply unit transformation converting pixel size to mm.
    xpix = xpix.decode('UTF-8')
    pix_unit = xpix[xpix.find(' ') + 1:]
    pix_num = float(xpix[:xpix.find(' ')])
    if pix_unit == 'inch':
        pix_num *= 25.4
    return data, pix_num
