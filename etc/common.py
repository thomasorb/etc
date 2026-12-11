import astropy.units as u

from .constants import LAMBDA_HALPHA  # noqa: F401  (réexporté)


def crop_to_bandwidth(scene, bandwidth):
    """Garde les bins du spectre dont le centre est dans la bande.

    N'utilise PAS Spectrum.crop() : celle-ci passe les nouveaux centres à
    rebin_flux_conserving(), qui ne regarde que leur nombre et garde toute
    la plage d'origine, donc ne coupe rien.
    """
    if bandwidth is None:
        return scene

    lo, hi = sorted(u.Quantity(b).to(u.AA).value for b in bandwidth)
    wave = scene.wavelength.to_value(u.AA)
    keep = (wave >= lo) & (wave <= hi)

    if keep.all():
        return scene
    if keep.sum() < 2:
        raise ValueError("la bande ne recouvre pas (assez) la scène")

    return scene._clone(
        wavelength=scene.wavelength[keep],
        flux=scene.flux[keep],
    )
