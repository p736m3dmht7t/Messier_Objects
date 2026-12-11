import urllib.request
import io
from astropy.io.votable import parse
from astropy import units as u
from astropy import constants as const

def get_standard_zeropoints(svo_filter_id):
    url = f"https://svo2.cab.inta-csic.es/svo/theory/fps/fps.php?ID={svo_filter_id}"
    
    try:
        # Fetch the XML data silently to suppress astropy's "Downloading..." printout
        response = urllib.request.urlopen(url)
        xml_data = response.read()
        votable = parse(io.BytesIO(xml_data))
        table = votable.get_first_table()
    except Exception as e:
        raise RuntimeError(f"Failed to fetch or parse data for {svo_filter_id}. Error: {e}")
        
    params = {p.name: p.value for p in table.params}
    
    if 'ZeroPoint' not in params:
        raise ValueError(f"Filter {svo_filter_id} did not return ZeroPoint data.")
        
    # Apply proper Astropy units
    zp_jy = float(params['ZeroPoint']) * u.Jy 
    width_eff = float(params['WidthEff']) * u.Angstrom
    wav_eff = float(params['WavelengthEff']) * u.Angstrom
    
    # 1. Convert Janskys to W/m^2/Angstrom using Astropy's spectral density equivalency
    zp_density = zp_jy.to(u.W / u.m**2 / u.Angstrom, equivalencies=u.spectral_density(wav_eff))
    
    # 2. Calculate Integrated Watts / m^2 (Density * Width)
    zp_watts_m2 = (zp_density * width_eff).value
    
    # 3. Calculate Integrated Photons / m^2 / sec
    photon_energy_joules = (const.h * const.c / wav_eff).to(u.Joule).value
    zp_photons_m2_s = zp_watts_m2 / photon_energy_joules
    
    print(f"Filter: {svo_filter_id}")
    print(f"Effective Wavelength: {wav_eff.value:.1f} Å")
    print(f"Effective Width:      {width_eff.value:.1f} Å")
    print(f"Zero Point (Watts):   {zp_watts_m2:.3e} W/m^2")
    print(f"Zero Point (Photons): {zp_photons_m2_s:.3e} photons/m^2/s\n")
    
    return zp_watts_m2, zp_photons_m2_s

# Fetch the authoritative integrated zero-points
v_watts, v_photons = get_standard_zeropoints('GCPD/Johnson.V')
b_watts, b_photons = get_standard_zeropoints('GCPD/Johnson.B')
r_watts, r_photons = get_standard_zeropoints('GCPD/Cousins.R')
r_watts, r_photons = get_standard_zeropoints('GCPD/Cousins.I')

# Output the SVO references for publication
print("-" * 70)
print("SVO FILTER PROFILE SERVICE CITATION & ACKNOWLEDGEMENT")
print("-" * 70)
print("Acknowledgement:")
print('  "This research has made use of the SVO Filter Profile Service')
print('   (Carlos Rodrigo), funded by MCIN/AEI/10.13039/501100011033/')
print('   through grant PID2023-146210NB-I00."\n')
print("References:")
print("  1. Rodrigo, C., Cruz, P., Aguilar, J.F., et al. 2024;")
print("     https://ui.adsabs.harvard.edu/abs/2024A%26A...689A..93R/abstract")
print("  2. The SVO Filter Profile Service. Rodrigo, C., Solano, E., Bayo, A., 2012;")
print("     https://ui.adsabs.harvard.edu/abs/2012ivoa.rept.1015R/abstract")
print("  3. The SVO Filter Profile Service. Rodrigo, C., Solano, E., 2020;")
print("     https://ui.adsabs.harvard.edu/abs/2020sea..confE.182R/abstract")
print("-" * 70)
