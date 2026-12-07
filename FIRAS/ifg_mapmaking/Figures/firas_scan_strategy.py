import numpy as np
import matplotlib.pyplot as plt
import healpy as hp
import astropy.units as u
import astropy.constants as c
from tqdm import tqdm


def mbb(nu, beta, T, nu0=857.):
    g = (c.h/(c.k_B*T*u.K)).to('GHz-1').value
    A = (nu/nu0)**(beta +3) * np.expm1(g*nu0) / np.expm1(g*nu)
    return np.nan_to_num(A)


thin = 100

scan_rate = (3.5*u.deg/u.min).to('deg/s')

v_slow = 0.8*u.cm/u.s
v_fast = 1.2*u.cm/u.s

d_long  = 7.07*u.cm
d_short = 1.76*u.cm


t_ss = (d_short/v_slow).to('s')

t_flyback = 0.42*u.s


n_ifg = 16

t_tot = [0]
d_tot = [0]

# For each ifg, add the 512 samples over t_ss, plus the flyback time.
ifg_ind = 0
for i in range(n_ifg):
    t_ifg = np.linspace(0, t_ss.value, 512) + t_tot[-1]
    d_ifg = np.linspace(0, d_short.value, 512) - d_short.value/2
    t_reset = t_ifg[-1] + t_flyback.value
    t_tot += t_ifg.tolist() + [t_reset]
    d_tot += d_ifg.tolist() + [0]

t_tot = np.array(t_tot[1:-1])
d_tot = np.array(d_tot[1:-1])
plt.plot(t_tot, t_tot*scan_rate,'.')

t_tot = t_tot[::thin]
d_tot = d_tot[::thin]
plt.figure()
plt.plot(t_tot, d_tot, '.')

lat = (t_tot*scan_rate).value
lat -= lat.mean()
lon = np.zeros_like(lat)
m = hp.read_map('COM_CompMap_ThermalDust-commander_2048_R2.00.fits')
T = hp.read_map('COM_CompMap_Dust-GNILC-Model-Temperature_2048_R2.00.fits')
beta = hp.read_map('COM_CompMap_Dust-GNILC-Model-Spectral-Index_2048_R2.00.fits')
#m_s = hp.smoothing(m, fwhm=7*np.pi/180)
pixels = hp.ang2pix(2048, lon, lat, lonlat=True)
hp.gnomview(m, xsize=200*2, reso=0.75/2, cmap='binary')
hp.gnomview(beta, xsize=200*2, reso=0.75/2, cmap='binary')
hp.projscatter(lon, lat, lonlat=True, c=t_tot, s=1, cmap='plasma')
plt.savefig('scatter.pdf')
plt.figure()
plt.plot(t_tot, m[pixels], '.')
plt.savefig('amp_timestream.pdf')
plt.figure()
plt.plot(t_tot, beta[pixels], '.')
plt.savefig('beta_timestream.pdf')
plt.figure()
plt.plot(t_tot, T[pixels], '.')
plt.savefig('temp_timestream.pdf')


dnu = 13.604162*2

nu = np.arange(dnu, 2000*80, dnu)

plt.close('all')

ifg = np.fft.ifft(mbb(nu, beta[0], T[0]))
d = np.fft.fftfreq(nu.size, d=dnu/30)
inds = np.argsort(d)
plt.figure()
plt.plot(d[inds], ifg.real[inds])
plt.xlim([-0.05, 0.05])

for loni, lati, t, p in tqdm(zip(lon, lat, t_tot, pixels), total=len(pixels)):
    #fig, axes = plt.subplots(nrows=3, ncols=2, figsize=(8, 14))
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(14, 8))
    
    # axes[0,0] is the map
    # axes[1,0] is the ifg
    
    # rest of the grid is
    # Amp(t)        Spec(t)
    # beta(t)       T(t)
    
    plt.sca(axes[0,0])
    hp.gnomview(m, xsize=200*2, reso=0.75/2, cmap='binary', hold=True, title='Dust @ 857 GHz', cbar=False, notext=False)
    hp.projscatter(loni, lati, lonlat=True, color=plt.cm.plasma(t/t_tot.max()), s=20)
    ifg = np.fft.ifft(mbb(nu, beta[p], T[p])).real

    axes[0,2].plot(d[inds], ifg.real[inds]/ifg.max(), c=plt.cm.plasma(t/t_tot.max()))
    axes[0,2].set_ylim([-0.5, 1.05])
    axes[0,2].set_xlim([-0.05, 0.05])
    axes[0,2].set_title('IFG (normalized)')
    axes[0,2].set_xlabel(r'Distance [cm]', fontsize=12)

    axes[1,0].plot(t_tot, m[pixels], 'k.')
    axes[1,0].plot(t, m[p], 'o', c=plt.cm.plasma(t/t_tot.max()), ms=10)
    axes[1,0].set_ylabel(r'$I_\nu$ @ 857 GHz [MJy/sr]', fontsize=20)

    axes[0,1].loglog(nu, mbb(nu, beta[p], T[p]), c=plt.cm.plasma(t/t_tot.max()))
    axes[0,1].set_xlim([45, 3e4])
    axes[0,1].set_xlabel(r'$\nu$ [GHz]', fontsize=12)
    axes[0,1].set_ylim(1e-6, 10)
    axes[0,1].set_title('SED (normalized)')

    axes[1,1].plot(t_tot, beta[pixels], 'k.')
    axes[1,1].set_ylabel(r'$\beta$', fontsize=20)
    axes[1,1].plot(t, beta[p], 'o', c=plt.cm.plasma(t/t_tot.max()), ms=10)

    axes[1,2].plot(t_tot, T[pixels], 'k.')
    axes[1,2].plot(t, T[p], 'o', c=plt.cm.plasma(t/t_tot.max()), ms=10)
    axes[1,2].set_ylabel(r'$T$ [K]', fontsize=20)

    plt.subplots_adjust(hspace=0.2, wspace=0.35)
    fig.supxlabel(r'Sample number')
    plt.savefig(f'normalized_{t:08.3f}.png')
    plt.close('all')

for loni, lati, t, di, p in tqdm(zip(lon, lat, t_tot, d_tot, pixels), total=len(pixels)):
    fig, axes = plt.subplots(nrows=2, ncols=3, figsize=(14, 8))
    
    plt.sca(axes[0,0])
    hp.gnomview(m, xsize=200*2, reso=0.75/2, cmap='binary', hold=True, title='Dust @ 857 GHz', cbar=False, notext=False)
    hp.projscatter(loni, lati, lonlat=True, color=plt.cm.plasma(t/t_tot.max()), s=20)
    ifg = np.fft.ifft(mbb(nu, beta[p], T[p])).real

    axes[0,2].plot(d[inds], ifg.real[inds], c=plt.cm.plasma(t/t_tot.max()))

    ind = np.argmin(abs(d-di))
    axes[0,2].plot(d[ind], ifg.real[ind], '.', ms=20, c=plt.cm.plasma(t/t_tot.max()))
    axes[0,2].set_ylim([-0.08, 0.18])
    axes[0,2].set_xlim([-0.05, 0.05])
    axes[0,2].set_title('IFG (unnormalized)')
    axes[0,2].set_xlabel(r'Distance [cm]', fontsize=12)

    axes[1,0].plot(t_tot, m[pixels], 'k.')
    axes[1,0].plot(t, m[p], 'o', c=plt.cm.plasma(t/t_tot.max()), ms=10)
    axes[1,0].set_ylabel(r'$I_\nu$ @ 857 GHz [MJy/sr]', fontsize=20)

    axes[0,1].loglog(nu, m[p]*mbb(nu, beta[p], T[p]), c=plt.cm.plasma(t/t_tot.max()))
    axes[0,1].set_xlim([45, 3e4])
    axes[0,1].set_xlabel(r'$\nu$ [GHz]', fontsize=12)
    axes[0,1].set_ylim(1e-2, 1e6)
    axes[0,1].set_title('SED (unnormalized)')

    axes[1,1].plot(t_tot, beta[pixels], 'k.')
    axes[1,1].set_ylabel(r'$\beta$', fontsize=20)
    axes[1,1].plot(t, beta[p], 'o', c=plt.cm.plasma(t/t_tot.max()), ms=10)

    axes[1,2].plot(t_tot, T[pixels], 'k.')
    axes[1,2].plot(t, T[p], 'o', c=plt.cm.plasma(t/t_tot.max()), ms=10)
    axes[1,2].set_ylabel(r'$T$ [K]', fontsize=20)

    plt.subplots_adjust(hspace=0.2, wspace=0.35)
    fig.supxlabel(r'Sample number')
    plt.savefig(f'unnormalized_{t:08.3f}.png')
    plt.close('all')

plt.figure()
for t, p in zip(t_tot, pixels):
    plt.loglog(nu, mbb(nu, beta[p], T[p]), c=plt.cm.plasma(t/t_tot.max()), rasterized=True, alpha=0.01, lw=1)
plt.xlim([45, 3e4])
plt.ylim(1e-6, 10)
plt.savefig('spectrum_timestream.pdf')

plt.figure()
for t, p in zip(t_tot, pixels):
    plt.loglog(nu, m[p]*mbb(nu, beta[p], T[p]), c=plt.cm.plasma(t/t_tot.max()), rasterized=True, alpha=0.05, lw=1)
plt.ylim(1e-2, 1e6)
plt.xlim([45, 3e4])
plt.savefig('sed_timestream.pdf')
plt.figure()

plt.figure()
for t, p in zip(t_tot, pixels):
    ifg = np.fft.ifft(m[p]*mbb(nu, beta[p], T[p])).real
    plt.plot(d[inds], ifg[inds], c=plt.cm.plasma(t/t_tot.max()), rasterized=True, alpha=0.05, lw=1)
plt.xlim([-0.05, 0.05])
plt.savefig('ifg_timestream.pdf')

plt.figure()
for t, p in zip(t_tot, pixels):
    ifg = np.fft.ifft(m[p]*mbb(nu, beta[p], T[p])).real
    plt.plot(d[inds], ifg[inds]/ifg.max(), c=plt.cm.plasma(t/t_tot.max()), rasterized=True, alpha=0.05, lw=1)
plt.xlim([-0.05, 0.05])
plt.savefig('ifg_timestream_normalized.pdf')



