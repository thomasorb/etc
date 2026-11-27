import astropy.units as u


#def test_integrate_flat(
#    flat_spectrum
#):
#
#    integ = flat_spectrum.integrate()
#
#    expected = (
#        1e-16
#        * (8000 - 4000)
#        * u.erg
#        / u.cm**2
#        / u.s
#    )
#
#    rel = (
#        integ / expected - 1
#    ).decompose().value
#
#    assert abs(rel) < 5e-5
