import numpy as np
import matplotlib.pyplot as plt
from rocketcea.cea_obj_w_units import CEA_Obj
########################################
#geometric properties
########################################
#convert to metric plz from cad specifically
IN_TO_M = 0.0254


throatID = 2.07 * IN_TO_M#in
throatThick = 0.049 * IN_TO_M #in
throatChanDia = 0.049 * IN_TO_M #in
chamberID = 4.21 * IN_TO_M #in
chamberThick = 0.098 * IN_TO_M #in
chamberLen = 240.5 #mm
chamberChanDia = 0.118 * IN_TO_M #in
exitID = 3.4 * IN_TO_M #in

eps = (exitID / throatID) ** 2
ctr = (chamberID / throatID) ** 2
ctrLen = 66.3546 #mm
divergingLen = 53.85 #mm

roc = 0.0395
engLen = chamberLen + ctrLen + divergingLen
channelCount = 54


########################################
#System parameters
########################################
resolution = 300
step = engLen / resolution
PumpRate = 4500 #GPH
ox = "LOX"
fuel = "ETHANOL"
thrust = 900 #lbf
Pc = 200 #psi
of = 1.0
ambient = 14.7 #psi
roomtemp = 70

initWaterTemp = 60 #F
initWaterPressure = 14.7 #psi


cea = CEA_Obj(
    oxName=ox, fuelName=fuel, fac_CR=ctr,
    cstar_units='m/s', pressure_units='psia', temperature_units='K',
    sonic_velocity_units='m/s', density_units='kg/m^3',
    specific_heat_units='J/kg-K', viscosity_units='poise',
    thermal_cond_units='W/cm-degC')
########################################
#Conversions
########################################
#gphtoMdotWater = 



########################################
#Fluid and Material Property Equations
########################################

def localwater(Temp, Press):

    t_celsius = Temp - 273.15

    #water dynamic visco as a funtion of T https://srd.nist.gov/jpcrdreprint/1.555581.pdf
    dt = 20.0 - t_celsius
    exponent = (dt / (t_celsius + 96.0)) * (1.2378 - 1.303e-3 * dt + 3.06e-6 * (dt**2) + 2.55e-8 * (dt**3))
    mu_uPa_s = 1002.0 * (10.0**exponent)

    #water Thermal conduct as a funtion of T https://www.nist.gov/system/files/documents/srd/jpcrd493.pdf
    k = 0.6065 * (-1.48445 + 4.12292 * ((t_celsius + 273.15) / 298.15) - 1.63866 * (((t_celsius + 273.15) / 298.15) ** 2))

    #water density as a funtion of T
    rho = 1000 #incomp

    #water cp as a funtion of T https://webbook.nist.gov/cgi/cbook.cgi?ID=C7732185&Mask=2 
    cp = (-203.6060 + 1523.290 * (Temp / 1000.0) - 3196.413 * ((Temp / 1000.0) ** 2) + 2474.455 * ((Temp / 1000.0) ** 3) + 3.855326 / ((Temp / 1000.0) ** 2)) / 0.01801528

    #water Tsat as a funtion of p
    Tsat = 100 #C

    return{'mu': mu_uPa_s, 'k': k, 'rho': rho, 'cp': cp, "Tsat": Tsat
    }


def localmaterial(T_kelvin):
    T = (T_kelvin - 273.15) * 1.8 + 32

    #7175 yield as function of T
    roomtempYield = 70000 #psi
    yieldpercent = 7 + 97 / (1 + np.e ** (.015 * (T - 388)))
    yield_stren = yieldpercent * roomtempYield

    #7175 E as function of T
    roomTempE = 10400000 #psi
    Epercent = 108.24 - 6.00 * np.e ** (0.0038 * T)
    E = Epercent * roomTempE

    #7175 alpha as function of T
    alpha = -0.00000081 * T ** 2 + 0.00387 * T + 12.05 #10e-6 in in F 

    #7175 conductivity as funtion of T
    k = -0.0000457 * T ** 2 + 0.0506 * T + 72.42 #BTUft hr degf

    #7175 Poisson's as funtion of T    
    nu = 0.33

    #Convert BTU/hr-ft-F to W/m-K
    k_SI = k * 1.730735  
    
    alpha_SI = alpha * 1e-6 * 1.8  
    
    #Convert psi to Pascals
    E_SI = E * 6894.757
    yield_stren_SI = yield_stren * 6894.757
    
    return{ 'yield_stren': yield_stren_SI, 'E': E_SI, 'alpha': alpha_SI, 'k': k_SI, 'poisson': nu
    }


def localGeometry(location, throatID, chamberID, exitID, throatThick, chamberThick, throatChanDia, chamberChanDia, chamberLen, ctrLen, roc):

    identifier = 0
    supersonic = 0
  
    if location < chamberLen:
        localHwallID = chamberID
        localCwallID = chamberID - 2 * chamberThick
        localWallThick = chamberThick
        localChanDia = chamberChanDia
        identifier = 1

    elif location < (chamberLen + ctrLen):
        # Contracting section
        # x is axial distance from the start of contraction (mm), ranging from 0 to ctrLen
        x = location - chamberLen
        frac_x = x / ctrLen

        # Piecewise cubic outputs radius in mm; multiply by 2 for diameter and divide by 1000 for meters
        localHwallID = 2.0 * (
            -7.560264353e-5 * x**3 - 0.0128475741 * x**2 + 0.02138564569 * x + 53.5
            if x <= 32.5975
            else -0.0004112185861 * x**3 + 0.07471523164 * x**2 - 4.617397987 * x + 123.2938412
        ) / 1000.0

        # Linear decrease from chamber values to throat values (already in meters)
        localWallThick = chamberThick + frac_x * (throatThick - chamberThick)
        localChanDia = chamberChanDia + frac_x * (throatChanDia - chamberChanDia)

        # Outer diameter of the hot wall (cold-wall inner diameter)
        localCwallID = localHwallID + 2.0 * localWallThick
        identifier = 2

    elif location == (chamberLen + ctrLen):
        #Throat
        supersonic = 1

        localHwallID = throatID
        localCwallID = throatID + throatThick
        localWallThick = throatThick
        localChanDia = throatChanDia
        identifier = 3

    elif location > (chamberLen + ctrLen):
        # Diverging section
        # x is axial distance from the throat (mm), ranging from 0 to divergingLen
        x = location - (chamberLen + ctrLen)
        frac_x = min(max(x / divergingLen, 0.0), 1.0)
        supersonic = 1

        # Piecewise cubic outputs radius in mm (26.35 mm at x=0 -> 43.50 mm at x=53.85 mm)
        R_mm = (
            0.001031115781 * x**3 + 0.03814798405 * x**2 + 0.004566679765 * x + 26.35
            if x <= 4.6979
            else 2.441569137e-6 * x**3 - 0.00223148859 * x**2 + 0.4520734643 * x + 25.24550046
        )

        # Convert radius in mm to inner diameter in meters
        localHwallID = (2.0 * R_mm) / 1000.0

        # Linear increase from throat values (x=0) back to chamber values (x=divergingLen)
        localWallThick = throatThick + frac_x * (chamberThick - throatThick)
        localChanDia = throatChanDia + frac_x * (chamberChanDia - throatChanDia)

        # Outer diameter of the hot wall (cold-wall inner diameter)
        localCwallID = localHwallID + 2.0 * localWallThick
        identifier = 4

    else:
        print("Error: Location is out of bounds.")
        localHwallID = 0
        localCwallID = 0
        localWallThick = 0
        localChanDia = 0

    
    return{"localHwallID": localHwallID, "localCwallID": localCwallID, "localWallThick": localWallThick, "localChanDia": localChanDia, "supersonic": supersonic, "identifier": identifier
    }


########################################
#Local Fluid Elements
########################################
def gasprops(ox, fuel, of, ctr, eps, pc, location, identifier, cea, localwallid):
    Isp, cstar, Tcomb, ch_mw, ch_gamma = cea.get_IvacCstrTc_ChmMwGam(Pc=pc, MR=of, eps=eps)
    rho_throat = cea.get_Densities(Pc=pc, MR=of, eps=eps)[1]
    vel_throat = cea.get_SonicVelocities(Pc=pc, MR=of, eps=eps)[1]
    mdot = rho_throat * vel_throat * np.pi * (throatID / 2) ** 2

    if identifier == 1:
        localtemp = cea.get_Temperatures(Pc=pc, MR=of, eps=eps)[0]
        localrho = cea.get_Densities(Pc=pc, MR=of, eps=eps)[0]
        
        ch_mach = cea.get_Chamber_MachNumber(Pc=pc, MR=of, fac_CR=ctr)
        ch_sonic = cea.get_Chamber_SonicVel(Pc=pc, MR=of, eps=eps)
        localvel = ch_mach * ch_sonic
        
        localcp, localmu, localK, localPR = cea.get_Chamber_Transport(Pc=pc, MR=of, eps=eps)
    
    elif identifier == 2:
        Rlocal = localwallid / 2
        
        Alocal = np.pi * (Rlocal ** 2)
        localeps = Alocal / ((throatID / 2) ** 2 * np.pi)

        #Progress fraction from Chamber (0.0) to Throat (1.0) based on area ratio
        # At chamber: localeps == ctr -> frac = 0.0
        # At throat:  localeps == 1.0 -> frac = 1.0
        frac = (ctr - localeps) / (ctr - 1.0)

        #[0] (chamber) and [1] (throat) arrays from cea_fac
        temps = cea.get_Temperatures(Pc=pc, MR=of, eps=eps)
        rhos = cea.get_Densities(Pc=pc, MR=of, eps=eps)
        ch_trans = cea.get_Chamber_Transport(Pc=pc, MR=of, eps=eps)
        tht_trans = cea.get_Throat_Transport(Pc=pc, MR=of, eps=eps)

        #Interpolate
        localtemp = temps[0] + frac * (temps[1] - temps[0])
        localrho = rhos[0] + frac * (rhos[1] - rhos[0])
        localvel = mdot / (localrho * Alocal)
        localcp = ch_trans[0] + frac * (tht_trans[0] - ch_trans[0])
        localmu = ch_trans[1] + frac * (tht_trans[1] - ch_trans[1])
        localK  = ch_trans[2] + frac * (tht_trans[2] - ch_trans[2])
        localPR = ch_trans[3] + frac * (tht_trans[3] - ch_trans[3])
    
    elif identifier == 3:
        localtemp = cea.get_Temperatures(Pc=pc, MR=of, eps=eps)[1]
        localrho = cea.get_Densities(Pc=pc, MR=of, eps=eps)[1]
        
        # Mach = 1.0 at the throat, so local velocity equals throat sonic velocity
        localvel = cea.get_SonicVelocities(Pc=pc, MR=of, eps=eps)[1]
        
        localcp, localmu, localK, localPR = cea.get_Throat_Transport(Pc=pc, MR=of, eps=eps)
    
    else:
        Rlocal = localwallid / 2
        
        Alocal = np.pi * Rlocal ** 2
        localeps = Alocal / ((throatID / 2) ** 2 * np.pi)

        localtemp = cea.get_Temperatures(Pc=pc, MR=of, eps=localeps)[2]
        localrho = cea.get_Densities(Pc=pc, MR=of, eps=localeps)[2]
        
        exit_mach = cea.get_MachNumber(Pc=pc, MR=of, eps=localeps)
        exit_sonic = cea.get_SonicVelocities(Pc=pc, MR=of, eps=localeps)[2]
        localvel = exit_mach * exit_sonic
        
        localcp, localmu, localK, localPR = cea.get_Exit_Transport(Pc=pc, MR=of, eps=localeps)
        

    localmu = localmu * 0.1     # Convert poise to Pa-s
    localK = localK * 100.0     # Convert W/cm-degC to W/m-K


    return {
        'mdot': mdot, 'localtemp': localtemp, 'localdensity': localrho, 
        'localvel': localvel, 'localcp': localcp, 'localmu': localmu, 
        'local_k': localK, 'localPR': localPR, 'cstar': cstar, 'ch_gamma': ch_gamma
    }


########################################
#1Dlocal Thermal
########################################
def localThermal(fluidprops, gasproperties, Geometry, localTWater):
    materialprops = localmaterial(roomtemp)
    WallConductivity = materialprops["k"]

    GasTemp = gasproperties['localtemp']                  # K
    GasDensity = gasproperties['localdensity']            # kg/m^3
    GasVelocity = gasproperties['localvel']               # m/s
    GasDynamicViscosity = gasproperties['localmu']        # Pa-s
    GasSpecificHeat = gasproperties['localcp']            # J/kg-K
    GasThermalConductivity = gasproperties['local_k']     # W/m-K
    GasPr = gasproperties['localPR']                      # dimensionless
    Gamma = gasproperties['ch_gamma']                     # dimensionless
    Cstar = gasproperties['cstar']                        # m/s

    WaterTemp = localTWater                               # K
    WaterDensity = fluidprops['rho']                      # kg/m^3
    WaterDynamicViscosity = fluidprops['mu'] * 1e-6       # Convert uPa-s from localwater() to Pa-s
    WaterSpecificHeat = fluidprops['cp']                  # J/kg-K
    WaterThermalConductivity = fluidprops['k']            # W/m-K

    LocalDia = Geometry['localHwallID']                   # m
    LocalWallThick = Geometry['localWallThick']           # m
    LocalChannelDia = Geometry['localChanDia']            # m
    identifier = Geometry['identifier']
    
    #(Pc in Pa: 200 psi = 1.379e6 Pa)
    Pc_Pa = Pc * 6894.757 if Pc < 10000 else Pc           # Auto-convert psi to Pa if needed
    ThroatArea = np.pi * ((throatID / 2.0) ** 2)          # m^2
    LocalArea = np.pi * ((LocalDia / 2.0) ** 2)           # m^2

    #dittus
    WaterMassflow = PumpRate * WaterDensity * 0.0000010515  # kg/s (from GPH)
    WaterPr = (WaterSpecificHeat * WaterDynamicViscosity) / WaterThermalConductivity
    
    WaterVelocity = WaterMassflow / (channelCount * (np.pi * ((LocalChannelDia / 2.0) ** 2)) * WaterDensity)
    ReWater = (WaterDensity * WaterVelocity * LocalChannelDia) / WaterDynamicViscosity
    WaterNusselts = 0.023 * (ReWater ** 0.8) * (WaterPr ** 0.4)
    WaterTransferCoeff = (WaterNusselts * WaterThermalConductivity) / LocalChannelDia

    Tolerance = 0.1
    omega = 0.6

    if identifier == 1:
        ReGas = (GasDensity * GasVelocity * LocalDia) / GasDynamicViscosity
        GasNusselts = 0.023 * (ReGas ** 0.8) * (GasPr ** 0.3)
        GasTransferCoeff = (GasNusselts * GasThermalConductivity) / LocalDia

        q = (GasTemp - WaterTemp) / (1.0 / GasTransferCoeff + LocalWallThick / WallConductivity + 1.0 / WaterTransferCoeff)
        Thw = GasTemp - (q / GasTransferCoeff)
        Tcw = WaterTemp + (q / WaterTransferCoeff)

    else:
        if identifier == 3:
            Mach_local = 1.0
        else:
            # Speed of sound a = sqrt(gamma * R_specific * T); or fallback via continuity/Bartz
            # Using energy relation from stagnation chamber temperature T0:
            # T0 / T_local = 1 + (gamma - 1)/2 * M^2  -->  M = sqrt(2/(gamma - 1) * (T0/T_local - 1))
            T_stag = GasTemp + (GasVelocity ** 2) / (2.0 * GasSpecificHeat)
            Mach_local = np.sqrt(max(0.0, (2.0 / (Gamma - 1.0)) * ((T_stag / GasTemp) - 1.0)))

        HotWallTemp = (GasTemp + WaterTemp) / 2.0
        PrevHotWallTemp = 0.0
        IterationCount = 0

        while abs(HotWallTemp - PrevHotWallTemp) > Tolerance:
            PrevHotWallTemp = HotWallTemp
            
            sigma = ((0.5 * (HotWallTemp / GasTemp) * (1.0 + ((Gamma - 1.0) / 2.0) * (Mach_local ** 2)) + 0.5) ** (0.8 - omega / 5.0) * (1.0 + ((Gamma - 1.0) / 2.0) * (Mach_local ** 2)) ** (omega / 5.0)) ** -1.0
            
            GasTransferCoeff = ((0.026 / (throatID ** 0.2)) * ((GasDynamicViscosity ** 0.2) * GasSpecificHeat / (GasPr ** 0.6)) * ((Pc_Pa / Cstar) ** 0.8) * ((throatID / roc) ** 0.1) * ((ThroatArea / LocalArea) ** 0.9) * sigma)
            
            q = (GasTemp - WaterTemp) / (1.0 / GasTransferCoeff + LocalWallThick / WallConductivity + 1.0 / WaterTransferCoeff)
            HotWallTemp = GasTemp - (q / GasTransferCoeff)
            
            IterationCount += 1
            if IterationCount > 1000:
                break

        Thw = HotWallTemp
        Tcw = WaterTemp + (q / WaterTransferCoeff)

    slice_surface_area = np.pi * LocalDia * step
    Q_dot_slice = q * slice_surface_area  # Watts (J/s)
    dTwater = Q_dot_slice / (WaterMassflow * WaterSpecificHeat)  # Kelvin rise per step

    return {
        'Thw': Thw,
        'Tcw': Tcw,
        'q': q,
        'dTwater': dTwater,
        'WaterVelocity': WaterVelocity,
        'hg': GasTransferCoeff,
        'hc': WaterTransferCoeff
    }

########################################
#1Dlocal Structural
########################################
def localStructural(Thermal, Geometry, localPwater, localTwater, fluidprops):
    Thw = Thermal['Thw']
    Tcw = Thermal['Tcw']
    WaterVelocity = Thermal['WaterVelocity']          # m/s

    localWallThick = Geometry['localWallThick']       # m
    R = Geometry['localHwallID'] / 2.0                # m
    LocalChannelDia = Geometry['localChanDia']        # m

    mat = localmaterial(Thw)
    E = mat['E']
    alpha = mat['alpha']
    poisson = mat['poisson']

    WaterDensity = fluidprops['rho']                  # kg/m^3
    WaterDynamicViscosity = fluidprops['mu'] * 1e-6   # Convert uPa-s to Pa-s

    hoopStress = ((Pc - localPwater) * R) / localWallThick
    HWThermalStress = -(E * alpha * (Thw - Tcw) / (2.0 * (1.0 - poisson)))
    totalStress = hoopStress + HWThermalStress

    ReWater = (WaterDensity * WaterVelocity * LocalChannelDia) / WaterDynamicViscosity
    
    # Surface roughness of cooling channel in meters (1.5e-6 m for machined aluminum)
    roughness = 1.5e-6  
    
    if ReWater > 2300:
        # Haaland explicit turbulent friction factor
        f = (-1.8 * np.log10(((roughness / LocalChannelDia) / 3.7) ** 1.11 + (6.9 / ReWater))) ** -2.0
    else:
        f = 64.0 / max(ReWater, 1.0)

    # Darcy-Weisbach pressure drop in Pascals (Pa)
    dP_Pa = f * (step / LocalChannelDia) * (0.5 * WaterDensity * (WaterVelocity ** 2))

    dPwater = -(dP_Pa / 6894.757)

    return { 'totalStress': totalStress, 'dPwater': dPwater
    }




########################################
#Displays
########################################
# def graphsNdata(x, GasTemp, ColdwallT, HotwallT, heatflux, waterTemp, waterPressure, wallStress):
#     #graph of engine contour with pressure display

#     #graph of engine contour with hotwall and coldwall T

#     #graph of engine contour with fluid temperature

#     #graph of engine contour with heatflux through channels
    
#     return{
#     }

def graphsNdata(x, GasTemp, ColdwallT, HotwallT, heatflux, waterTemp, waterPressure, wallStress):
    x_arr = np.array(x)
    heatflux_MW = np.array(heatflux) / 1e6      # Convert W/m^2 to MW/m^2
    wallStress_MPa = np.array(wallStress) / 1e6 # Convert Pa to MPa

    # Reconstruct inner wall radius (mm) across x for the engine contour overlay
    contour_r_mm = np.array([
        localGeometry(
            loc, throatID, chamberID, exitID, throatThick, chamberThick,
            throatChanDia, chamberChanDia, chamberLen, ctrLen, roc
        )['localHwallID'] * 500.0
        for loc in x_arr
    ])

    def add_contour(ax):
        ax_c = ax.twinx()
        ax_c.plot(x_arr, contour_r_mm, color='dimgray', linestyle='--', linewidth=1.2, label='Wall Contour')
        ax_c.fill_between(x_arr, 0, contour_r_mm, color='gray', alpha=0.08)
        ax_c.set_ylabel('Inner Radius (mm)', color='dimgray')
        ax_c.tick_params(axis='y', labelcolor='dimgray')
        ax_c.set_ylim(0, np.max(contour_r_mm) * 1.25)
        return ax_c

    fig, axes = plt.subplots(3, 2, figsize=(14, 12), sharex=True)
    fig.suptitle('Regenerative Cooling 1D Thermal & Structural Analysis', fontsize=14, fontweight='bold')

    # 1. Engine contour with coolant pressure display
    ax1 = axes[0, 0]
    add_contour(ax1)
    ax1.plot(x_arr, waterPressure, color='tab:blue', linewidth=2, label='Coolant Pressure')
    ax1.set_ylabel('Coolant Pressure (psi)', color='tab:blue')
    ax1.tick_params(axis='y', labelcolor='tab:blue')
    ax1.set_title('Coolant Pressure vs. Engine Contour')
    ax1.grid(True, alpha=0.3)

    # 2. Engine contour with hot-wall and cold-wall temperatures
    ax2 = axes[0, 1]
    add_contour(ax2)
    ax2.plot(x_arr, HotwallT, color='tab:red', linewidth=2, label='Hot-Wall Temp ($T_{hw}$)')
    ax2.plot(x_arr, ColdwallT, color='tab:orange', linewidth=2, label='Cold-Wall Temp ($T_{cw}$)')
    ax2.set_ylabel('Wall Temperature (K)')
    ax2.set_title('Hot-Wall & Cold-Wall Temperatures vs. Engine Contour')
    ax2.legend(loc='upper left')
    ax2.grid(True, alpha=0.3)

    # 3. Engine contour with coolant fluid temperature
    ax3 = axes[1, 0]
    add_contour(ax3)
    ax3.plot(x_arr, waterTemp, color='tab:cyan', linewidth=2, label='Coolant Temp')
    ax3.set_xlabel('Axial Location (mm)')
    ax3.set_ylabel('Coolant Temperature (K)', color='tab:cyan')
    ax3.tick_params(axis='y', labelcolor='tab:cyan')
    ax3.set_title('Coolant Temperature vs. Engine Contour')
    ax3.grid(True, alpha=0.3)

    # 4. Engine contour with heat flux through channels
    ax4 = axes[1, 1]
    add_contour(ax4)
    ax4.plot(x_arr, heatflux_MW, color='tab:purple', linewidth=2, label='Heat Flux')
    ax4.set_xlabel('Axial Location (mm)')
    ax4.set_ylabel('Heat Flux (MW/m²)', color='tab:purple')
    ax4.tick_params(axis='y', labelcolor='tab:purple')
    ax4.set_title('Heat Flux vs. Engine Contour')
    ax4.grid(True, alpha=0.3)

    # 5. Engine contour with total wall stress
    ax5 = axes[2, 0]
    add_contour(ax5)
    ax5.plot(x_arr, wallStress_MPa, color='tab:green', linewidth=2, label='Total Wall Stress')
    ax5.set_xlabel('Axial Location (mm)')
    ax5.set_ylabel('Total Stress (MPa)', color='tab:green')
    ax5.tick_params(axis='y', labelcolor='tab:green')
    ax5.set_title('Wall Stress vs. Engine Contour')
    ax5.grid(True, alpha=0.3)

    # 6. Summary callout panel in bottom-right slot
    ax6 = axes[2, 1]
    ax6.axis('off')
    summary_text = (
        f"Peak Summary\n"
        f"{'-'*32}\n"
        f"Max Hot-Wall Temp:   {np.max(HotwallT):.1f} K\n"
        f"Max Cold-Wall Temp:  {np.max(ColdwallT):.1f} K\n"
        f"Peak Heat Flux:      {np.max(heatflux_MW):.2f} MW/m²\n"
        f"Coolant Temp Rise:   {waterTemp[-1] - waterTemp[0]:.1f} K\n"
        f"Coolant Pressure Drop: {waterPressure[0] - waterPressure[-1]:.2f} psi\n"
        f"Peak Compressive Stress: {np.min(wallStress_MPa):.1f} MPa\n"
        f"Peak Tensile Stress:     {np.max(wallStress_MPa):.1f} MPa"
    )
    ax6.text(
        0.05, 0.5, summary_text, transform=ax6.transAxes,
        fontsize=11, verticalalignment='center', family='monospace',
        bbox=dict(boxstyle='round,pad=0.6', facecolor='whitesmoke', edgecolor='lightgray')
    )

    plt.tight_layout()
    plt.show()

    return {
        'max_Thw_K': float(np.max(HotwallT)),
        'max_Tcw_K': float(np.max(ColdwallT)),
        'peak_heatflux_MW_m2': float(np.max(heatflux_MW)),
        'coolant_dT_K': float(waterTemp[-1] - waterTemp[0]),
        'coolant_dP_psi': float(waterPressure[0] - waterPressure[-1]),
        'max_abs_stress_MPa': float(np.max(np.abs(wallStress_MPa)))
    }


########################################
#Main
########################################
print("Starting analysis...")
location = 0
localPWater = initWaterPressure
localTWater = initWaterTemp

x = []
GasTemp = []
ColdwallT = []
HotwallT = []
heatflux = []
waterTemp = []
waterPressure = []
wallStress = []


while location <= engLen:
    Geometry = localGeometry(location, throatID, chamberID, exitID, throatThick, chamberThick, throatChanDia, chamberChanDia, chamberLen, ctrLen, roc)
    fluidprops = localwater(localTWater, localPWater, Geometry["identifier"])
    gasproperties = gasprops(ox, fuel, of, ctr, eps, Pc, location, Geometry["identifier"], cea, Geometry["localHwallID"])
    Thermal = localThermal(fluidprops, gasproperties, Geometry, localTWater)
    Structural = localStructural(Thermal, Geometry, localPWater, localTWater, fluidprops)

    #Data Saving
    x.append(location)
    GasTemp.append(gasproperties['localtemp'])
    ColdwallT.append(Thermal['Tcw'])
    HotwallT.append(Thermal['Thw'])
    heatflux.append(Thermal['q'])
    waterTemp.append(localTWater)
    waterPressure.append(localPWater)
    wallStress.append(Structural['totalStress'])

    #Stepping
    localTWater += Thermal['dTwater']
    localPWater += Structural['dPwater']
    location += step

print("Analysis Complete.")
graphsNdata(x, GasTemp, ColdwallT, HotwallT, heatflux, waterTemp, waterPressure, wallStress)