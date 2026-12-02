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
chamberLen = 9.49 * IN_TO_M #in
chamberChanDia = 0.118 * IN_TO_M #in
exitID = 3.4 * IN_TO_M #in

eps = (exitID / throatID) ** 2
ctr = (chamberID / throatID) ** 2
ctrLen = 
divergingLen = 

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

initWaterTemp = 
initWaterPressure =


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
        #contracting
        localHwallID = 
        localCwallID = 
        localWallThick = 
        localChanDia = 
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
        #diverging
        supersonic = 1
    
        localHwallID =
        localCwallID =
        localWallThick =
        localChanDia =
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
def graphsNdata(x, GasTemp, ColdwallT, HotwallT, heatflux, waterTemp, waterPressure, wallStress):
    #graph of engine contour with pressure display

    #graph of engine contour with hotwall and coldwall T

    #graph of engine contour with fluid temperature

    #graph of engine contour with heatflux through channels
    
    return{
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