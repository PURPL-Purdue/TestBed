import numpy as np
import matplotlib.pyplot as plt
from rocketcea.cea_obj import CEA_Obj

########################################
#geometric properties
########################################
throatID = 
throatThick = 
throatChanDia = 
chamberID = 
chamberThick = 
chamberLen = 
chamberChanDia = 
exitID = 

eps = (exitID / throatID) ** 2
ctr = (chamberID / throatID) ** 2
ctrLen = 

roc = 
engLen = 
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

initWaterTemp = 
initWaterPressure =

cea_fac = CEA_Obj(oxName=ox, fuelName=fuel, fac_CR = ctr)

########################################
#Conversions
########################################
gphtoMdotWater = 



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


    return{'mu': mu_uPa_s, 'k': k, 'rho': rho, 'cp': cp
    }


def localmaterial(Thermal):
    T = Thermal['Hw']

    #7175 yield as function of T
    yield = 

    #7175 E as function of T
    E = 

    #7175 alpha as function of T
    alpha = 

    #7175 conductivity as funtion of T
    k = 

    #7175 Poisson's as funtion of T    
    nu = 
    
    return{ 'yield': yield, 'E': E, 'alpha': alpha, 'k': k, 'poisson': nu
    }


def localGeometry(location, throatID, chamberID, exitID, throatThick, chamberThick, throatChanDia, chamberChanDia, chamberLen, ctrLen, roc):

    supersonic = 0
  
    if location < chamberLen:
        localHwallID = chamberID
        localCwallID = chamberID - 2 * chamberThick
        localWallThick = chamberThick
        localChanDia = chamberChanDia

    elif location < (chamberLen + ctrLen):
        localHwallID = 
        localCwallID = 
        localWallThick = 
        localChanDia = 

    elif location >= (chamberLen + ctrLen):
        supersonic = 1

        localHwallID =
        localCwallID =
        localWallThick =
        localChanDia =

    else:
        print("Error: Location is out of bounds.")
        localHwallID = 0
        localCwallID = 0
        localWallThick = 0
        localChanDia = 0

    
    return{"localHwallID": localHwallID, "localCwallID": localCwallID, "localWallThick": localWallThick, "localChanDia": localChanDia, "supersonic": supersonic
    }


########################################
#Local Fluid Elements
########################################
def fluidprops():
    
    
    
    return{
    }


def gasprops(ox, fuel, of, ctr, eps, pc, location):
    




    return {
        'cstar': cstar, 'Isp': Isp, 'Ve': Ve, 'Cf': Cf, 
        'mdot': mdot, 'localtemp': localtemp, 'localdensity': localrho, 
        'localvel': localvel, 'localcp': localcp, 'localmu': localmu, 
        'local_k': localK, 'localPR': localPR, 'ch_gamma': ch_gamma,
    }


########################################
#1Dlocal Thermal
########################################
def localThermal(fluidprops, gasprops):
    
    
    
    return{'tHw': Thw, 'tCw': Tcw, 'q': q, 'dTwater': dTwater
    }

########################################
#1Dlocal Structural
########################################
def localStructural(Thermal, Geometry, localmaterial, localPwater, localTwater):
    #Identifiers
    Thw = Thermal['Thw']
    Tcw = Thermal['Tcw']

    localWallThick = Geometry['localWallThick']
    R = Geometry['localHwallID'] / 2

    E = localmaterial['E']
    alpha = localmaterial['alpha']
    poisson = localmaterial['poisson']
    


    #stress calcs
    hoopStress = ((Pc - localPwater) * R) / localWallThick
    HWThermalStress = -(E * alpha * (Thw - Tcw) / (2 *(1 - poisson)))

    totalStress = hoopStress + HWThermalStress

    #Darcy drop
    dPwater = 

    return{'totalStress': totalStress, 'dPwater': dPwater
    }



########################################
#Displays
########################################
def graphsNdata():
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
    Geometry = localGeometry(location, throatID, chamberID, exitID, throatThick, chamberThick, throatChanDia, chamberChanDia)
    fluidprops = localwater(localTWater, localPWater)
    gasprops = gasprops(ox, fuel, of, ctr, eps, Pc, location)
    Thermal = localThermal(fluidprops, gasprops)
    materialprops = localmaterial(Thermal)
    Structural = localStructural(Thermal, Geometry, materialprops, localPWater, localTWater)

    #Data Saving
    x.append(location)
    GasTemp.append(gasprops['T'])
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