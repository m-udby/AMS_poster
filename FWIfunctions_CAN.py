# This is a collection of functions including functions for the Canadian Fire Weather Index

# Taejin Park
# 2021-10-06
# taejin1392@gmail.com


"""
# The following functions are adopted from 
# https://github.com/buckinha/pyfwi.git
# Main modification is changing point based calculation to 2d array based calculation using numpy array

# FWI Functions:
# FFMC - takes temperature, relative humidity, wind speed, rain, and a previous FFMC value to produce the current FFMC value
# DMC - takes temperature, relative humidity, rainfall, previous DMC value, latitude, and current month to produce the current DMC value
# DC - takes temperature, rain, the previous DC value, latititude, and current month to produce the current DC value
# ISI - takes the wind speed and current FFMC value to produce the current ISI value
# BUI - takes the current DMC and DC values to produce the current BUI value
# FWI - takes the current ISI and BUI values to produce the current FWI value
"""


import numpy as np
import math as my 

def calFFMC(day_tas,day_rh,day_rain,day_wind,day_rs,ffmc0): 
    """
    Calculates today's Fine Fuel Moisture Code

    PARAMETERS
    ----------
    TEMP (day_tas) is the 12:00 LST temperature in degrees celsius
    RH (day_rh) is the 12:00 LST relative humidity in %
    WIND (day_wind) is the 12:00 LST wind speed in kph
    RAIN (day_prec) is the 24-hour accumulated rainfall in mm, calculated at 12:00 LST
    RAD (day_rs) is the 12 hour shortwave radiation
    FFMCPrev is the previous day's FFMC    
    """
    
    load = 0.3 #KNOB THIS IS EFFECTIVE WEIGHT OF BIOMASS 0.01 for TRACE, 0.3 for CAN, 0.8 for NEB, 1.1 for OVER
    
    #mo = (147.2*(101.0 - ffmc0))/(59.5 + ffmc0)   
    mo = (147.2772*(101.0 - ffmc0))/(59.5 + ffmc0)
    
    #rf = day_prec-0.5
    
    
    #mr = np.full(day_tas.shape,250)
    mr = np.full(day_tas.shape,
                 250)
    
    #mr1 = mo + 42.5 * rf * np.exp(-100.0 / (251.0 - mo)) * (1.0-np.exp(-6.93 / rf))
    #mr2 = mo + 42.5 * rf * np.exp(-100.0 / (251.0 - mo)) * (1.0-np.exp(-6.93 / rf)) + 0.0015 * pow(mo - 150.0, 2) * pow(rf, .5)
    MCr = mo + (day_rain/load) * 100
    #mr = np.where(mo<=150, mr1, mr2)
    #mr = np.where(mr>250, 250, mr)
    mr  = np.where(MCr < 250,
                  MCr,
                  mr)
    
    #mo = np.where(day_prec>0.5, mr, mo)
    mo = np.where(day_rain>0,
                  mr,
                  mo)
    #TEMP FROM RAD
    Tf = day_tas + 35.07 * day_rs * pow(my.e,
                                        (-0.034 * day_wind) #FINAL PAPER SAYS -0.06215 FOR L VALUE BUT PUBLISHED CODE USES -0.034
                                       )
    #print("RAD Min:", np.min(day_rs).item())  
    #print("RAD Mean:", np.mean(day_rs).item())
    #print("RAD Max:", np.max(day_rs).item())
    #print("RH Min:", np.min(day_rh).item())  
    #print("RH Mean:", np.mean(day_rh).item())
    #print("RH Max:", np.max(day_rh).item())
    #print("Tas Min:", np.min(day_tas).item())  
    #print("Tas Mean:", np.mean(day_tas).item())
    #print("Tas Max:", np.max(day_tas).item())
    #print("Tf Min:", np.min(Tf).item())  
    #print("Tf Mean:", np.mean(Tf).item())
    #print("Tf Max:", np.max(Tf).item())
    #AMBIENT TEMP
    esT= 6.107 * pow(10,
                     ((7.5*day_tas)/(237+day_tas))
                    )
    #FUEL RELATIVE HUMIDITY
    esTf= 6.107 * pow(10,((7.5*Tf)/(237+Tf)))
    RHf = day_rh * (esT/esTf) #(day_rh / 100)
    RHf = np.clip(RHf, 0.0, 100.0)
    #RHf = np.where(Tf > day_tas,
    #               RHf,
    #               day_rh) #THE PUBLISHED CODE MAKES THIS BRANCH WHILE FP DID NOT AMU
    #print("RHf Min:", np.min(RHf).item())  
    #print("RHf Mean:", np.mean(RHf).item())
    #print("RHf Max:", np.max(RHf).item()) 
    
                   
    
    t = 1 #this is the timestep in hours between last calculation USED IN MCdrying AND MCwetting AMU
    
    EMCd = (1.62 * pow(RHf,0.532) + 13.7 * pow(my.e, (RHf - 100)/13.0) + 0.27 * (26.67 - Tf)*(1-pow(my.e,(-0.115*RHf))))
    EMCw = (1.42 * pow(RHf,0.512) + 12.0 * pow(my.e,(RHf - 100)/18.0) + 0.27 * (26.67 - Tf)*(1-pow(my.e,(-0.115*RHf))))
                                                                                             
    Rf = day_rh / 100
    Kgrass = 0.897 * pow(my.e,0.0365 * Tf) * (0.424 * (1 - pow(Rf,1.7)) + 0.0694 * pow(day_wind,0.5)* (1 - pow(Rf, 8)))
    MCdrying = EMCd + (mo - EMCd) * pow(my.e,(-Kgrass*t))
                                                 
    Rf = (100-day_rh) / 100
    Kgrass = 0.897 * pow(my.e,0.0365 * Tf) * (0.424 * (1 - pow(Rf,1.7)) + 0.0694 * pow(day_wind,0.5)* (1 - pow(Rf, 8)))
    MCwetting = EMCw +(mo - EMCw) * pow(my.e,(-Kgrass*t))
    grasscondition = [np.logical_and(EMCw <= mo,
                                     mo <= EMCd),
                       mo > EMCd,
                       mo < EMCw
                      ]
    indexoptions = [mo,
                   MCdrying,
                   MCwetting]
    MC = np.select(grasscondition,
                   indexoptions)
    rawFFMC = 59.5 * ((250-MC)/(147.2772 + MC)) #AMU 26DEC2026 RENAMED FROM FFMC TO rawFFMC TO REFLECT UNCURE STATUS

    ###
    #THIS IS WHERE WE SURRIPTITIOUSLY INSERT THE REST OF THE GFMC ACROBATICS INTO THE EQUATION
    #IT WILL JUST PUT OUT THE GFMC AS A FINAL PRODUCT AFTER WE DO ALL THIS UNDER THE HOOD
    ###
    #CURING TO FFMC FUNC 
    ##https://cffdrs.github.io/website_en/tutorials/Hourly_FWI_Python
    ##LINE 434
    def ffmc_to_mcffmc(ffmc):
        C_FFMC = 14875 / 101
        return C_FFMC * (101 - ffmc) / (59.5 + ffmc)
    FFMC = ffmc_to_mcffmc(rawFFMC)
    wind2m_open_factor = 0.75 #KNOB
    Intercept = 1.49
    Cmoisture = -0.11
    Cwind = 0.075
    
    wind2m = wind2m_open_factor * day_wind
    probign = 1.0 / (1.0 + np.exp(-1.0 * (Intercept + Cmoisture * FFMC + Cwind * wind2m)))
    
    #CURING
    ##SEASONAL CURING FUNCTION IN util.py
    #calendar_array = pd.to_datetime(ds["time"].values).to_pydatetime()
    def seasonal_curing_xr(calendar, start_doy=71): #CANADA VALUES, NEBRASKA start_doy=60
        PERCENT_CURED = np.array([ # OKLAHOMA VALUES ESTIMATED FROM HERE https://www.mdpi.com/2571-6255/8/12/469#Results_a4
            96.0, 
            95.0, 
            93.0, 
            92.0, 
            90.5, 
            88.4, 
            84.4, 
            78.1, 
            68.7, 
            50.3,
            32.9, 
            23.0, 
            22.0, 
            21.0, 
            20.0, 
            25.7, 
            35.0, 
            43.0, 
            49.8, 
            60.0,
            68.0, 
            72.0, 
            75.0, 
            78.9, 
            86.0, 
            96.0
        ])
        doy = calendar["time"].dt.dayofyear
        days_in = ((doy - start_doy) % 365) + 1
        xp = np.arange(len(PERCENT_CURED)) * 10
        return np.interp(days_in, xp, PERCENT_CURED)
    curing_factor = np.where(seasonal_curing_xr(day_tas) >= 20.0,
                             (1.036 / (1 + 103.989 * np.exp(-0.0996 * (seasonal_curing_xr(day_tas)-20)))),
                             0.0) 
    #if np.min(probign) > 0 :
    #    print(f"YES The probign min for this day is {np.min(probign)}")
    #    print(f"The probign mean for this day is {np.mean(probign)}")
    #    print(f"The probign max for this day is {np.max(probign)}")
    
    newPign = curing_factor * probign #LINE 468
    #if np.min(newPign) > 0 :
    #    print(f"YES The newPign min for this day is {np.min(newPign)}")
    #    print(f"The newPign mean for this day is {np.mean(newPign)}")
    #    print(f"The newPign max for this day is {np.max(newPign)}")
    
    egmc = np.where(newPign > 0.0,
                    (np.log(newPign / (1.0 - newPign)) - Intercept - Cwind * wind2m) / Cmoisture,
                     250
                    ) #PER THE GITHUB CODE, THIS IS WHAT IS NECESSARY TO GET THE ACTUAL GFMC
    #GFMC APPEARS TO BE A TWO-PART PROCESS !!!
    #if np.min(egmc) > 0 :
    #    print(f"YES The EGMC min for this day is {np.min(egmc)}")
    ##    print(f"The EGMC mean for this day is {np.mean(egmc)}")
    #    print(f"The EGMC max for this day is {np.max(egmc)}")
          
    egmc = np.where(egmc > 250,
                    250,
                    egmc)
    #print(f"Ingite calc fails this day were {(newPign == 0).sum()}")
    #print(f"EGMC Min for this step is {np.min(egmc).item()}")
    #print(f"FFMC Min for this steps is {np.min(FFMC).item()}")
    #print(f"Subtracted, this means the EGMC Min without moisture update is {np.min(egmc-FFMC).item()}")
    #print(f"EGMC Mean for this step is {np.mean(egmc).item()}")
    #print(f"FFMC Mean for this steps is {np.mean(FFMC).item()}")
    #print(f"Subtracted, this means the EGMC Mean without moisture update is {np.mean(egmc-FFMC).item()}")
    #print(f"EGMC Max for this step is {np.max(egmc).item()}")
    #print(f"Subtracted, this means the FFMC Max for this steps is {np.max(FFMC).item()}")
    #print(f"EGMC Max without moisture update is {np.max(egmc-FFMC).item()}\n")
                 
    def mcffmc_to_ffmc(mcffmc):
        C_FFMC = 14875 / 101
        return 59.5 * (250 - mcffmc) / (C_FFMC + mcffmc)              
    FFMC = mcffmc_to_ffmc(egmc)
    return FFMC, rawFFMC
# end: calFFMC



def calDMC(day_tas,day_rh,day_prec,lat_var,iday,dmc0):
    """
    Calculates today's Duff Moisture Code   

    PARAMETERS
    ----------
    TEMP is the 12:00 LST temperature in degrees celsius
    RH is the 12:00 LST relative humidity in %
    RAIN is the 24-hour accumulated rainfall in mm, calculated at 12:00 LST
    DMCPrev is the prevvious day's DMC
    Lat is the latitude in decimal degrees of the location for which calculations are being made
    Month is the month of Year (1..12) for the current day's calculations.
    """
    
    re = 0.92 * day_prec - 1.27
    mo = 20.0 + np.exp(5.6348 - dmc0 / 43.43)
    b1 = 100.0 / (0.5 + 0.3 * dmc0)
    b2 = 14.0 - 1.3 * np.log(dmc0)
    b3 = 6.2 * np.log(dmc0) - 17.2
    b = b3
    b = np.where(dmc0<=33.0, b1, b)
    b = np.where((dmc0>33.0) & (dmc0<=65.0), b2, b)
    mr = mo + 1000.0 * re / (48.77 + b * re)
    pr = 244.72 - 43.43 * np.log(mr - 20.0)
    dmc1 = np.where(pr>0.0, pr, 0)
    dmc0 = np.where(day_prec>1.5,dmc1,dmc0)

    d1 = daylength(iday,lat_var)
    k = 1.894 * (day_tas + 1.1) * (100.0 - day_rh) * d1 * 0.000001
    k = np.where(day_tas>-1.1,k,0.0)
    DMC = dmc0 + 100.0 * k
    return DMC
# end: calDMC



def calDC(day_tas,day_prec,lat_var,imonth,dc0):
    """
    Calculates today's Drought Code Parameters:
    TEMP is the 12:00 LST temperature in degrees celsius
    RAIN is the 24-hour accumulated rainfall in mm, calculated at 12:00 LST
    DCPrev is the previous day's DC
    LAT is the latitude in decimal degrees of the location for which calculations are being made
    MONTH is the month of Year (1..12) for the current day's calculations.
    """
    rd = 0.83 * day_prec - 1.27
    Qo = 800.0 * np.exp(-dc0 / 400.0)
    Qr = Qo + 3.937 * rd
    Dr = 400.0 * np.log(800.0 / Qr)
    dc1 = np.where(Dr>0.0,Dr,0.0)
    dc0 = np.where(day_prec>2.8,dc1,dc0)

    Lf = DryingFactor(lat_var, imonth-1)
    V = 0.36 * (day_tas+2.8) + Lf
    V = np.where(day_tas>-2.8,V,Lf)
    V = np.where(V<0.0,0.0, V)
    DC = dc0 + 0.5 * V
    return DC
# end: calDC



def calISI(day_wind,FFMC, day_tas):##REFERENCE THIS TO HERE https://connectsci.au/wf/article/32/8/1212/86700/Calculating-fire-danger-of-cured-grasslands-in
    """
    Calculates today's Initial Spread Index

    PARAMETERS
    ----------
    WIND is the 12:00 LST wind speed in kph
    FFMC is the current day's FFMC
    """
    #windnormal = day_wind / (5.5 * 3.6) #CHECK THAT WE NEED THE 3.6 CONVERSION
    #denominator = pow(0.31 + FFMC,
    #                  5
    #                 )
    #numerator = np.exp(windnormal) * 0.0581
    #ISI = numerator / denominator
    
    #fWIND = np.exp(0.05039 * day_wind)
    #m = 147.2 * (101.0 - FFMC) / (59.5 + FFMC)
    #fF = 91.9 * np.exp(-0.1386 * m) * (1.0 + pow(m, 5.31) / 49300000.0)
    #ISI = 0.208 * fWIND * fF
    #CURING
    
    
    def seasonal_curing_xr(calendar, start_doy=71): #CANADA VALUES, NEBRASKA start_doy=60
        PERCENT_CURED = np.array([ # OKLAHOMA VALUES ESTIMATED FROM HERE https://www.mdpi.com/2571-6255/8/12/469#Results_a4
            96.0, 
            95.0, 
            93.0, 
            92.0, 
            90.5, 
            88.4, 
            84.4, 
            78.1, 
            68.7, 
            50.3,
            32.9, 
            23.0, 
            22.0, 
            21.0, 
            20.0, 
            25.7, 
            35.0, 
            43.0, 
            49.8, 
            60.0,
            68.0, 
            72.0, 
            75.0, 
            78.9, 
            86.0, 
            96.0
        ])
        
        doy = calendar["time"].dt.dayofyear
        days_in = ((doy - start_doy) % 365) + 1

        # Linearly interpolate against the 10-day lookup table
        xp = np.arange(len(PERCENT_CURED)) * 10
        return np.interp(days_in, xp, PERCENT_CURED)
    curing_factor = np.where(seasonal_curing_xr(day_tas) >= 20.0,
                             (1.036 / (1 + 103.989 * np.exp(-0.0996 * (seasonal_curing_xr(day_tas)-20)))),
                             0.0)
    def standing_grass_spread_ROS(day_wind, FFMC, curing_factor):
    #  /*  standing grass  Rate  of spread from cheney 1998  (and new CSIRO grassland code)
    #   We use this for standing grass in our post-winter context
    #   ITS only the WIND function that chnges here between cut and standing
    #   --ws=10 m open wind km/h
    #   --mc = moisture content in grass  (%)
    #   --cur = percentage of grassland cured  (%)
    #   output should be ROS in m/min   */
    
        #FFMC = 147.2772 * (101.0 - FFMC) / (59.5 + FFMC)      # code → percent moisture
        #fm = np.where(
        #    mc <= 12.0,
        #    np.exp(-0.108 * mc),
        #    np.where(np.round(day_wind) <= 10.0,
        #             0.684 - 0.0342 * mc,
        #             0.547 - 0.0228 * mc),
        #)
        fw = np.where(day_wind < 5,
                      (0.054 + 0.269 * day_wind),
                      (1.4 + 0.838 * (day_wind - 5.0) ** 0.844)
                     )
        fw = fw * 16.67
        fmconditions = [np.logical_and(FFMC < 20.0,
                                       np.round(day_wind) < 10.0,
                                       out=None,
                                       where=True),
                        np.logical_and(FFMC < 23.9,
                                       np.round(day_wind) >= 10.0,
                                       out=None,
                                       where=True)]
        fmoptions = [0.6838 - 0.0342 * FFMC,
                     0.547 - 0.0228 * FFMC
        ]
                        

        fm = np.where(FFMC < 12,
                      np.exp(-0.108 * FFMC),
                      np.select(fmconditions,
                                fmoptions,
                                default=0.0)
                     )
        fm = np.where(fm < 0,
                      0.0,
                      fm)
        cf = curing_factor
        return fw * fm * cf
    def matted_grass_spread_ROS(day_wind, FFMC, curing_factor):
    #  /*  CUT grass  Rate  of spread from cheney 1998  (and new CSIRO grassland code
    #   We use this for MATTED grass in our post-winter context
    #   --ws=10 m open wind km/h
    #   --mc = moisture content in  cured grass  (%)
    #   --cur = percentage of grassland cured  (%)
    #   output should be ROS in m/min   */
        fw = np.where(day_wind < 5, 
                      (0.054 + 0.209 * day_wind),
                      (1.1 + 0.715 * (day_wind - 5.0) ** 0.844)
        )
        fw = 16.67 * fw
        fmconditions = [np.logical_and(FFMC < 20.0,
                                       np.round(day_wind) < 10.0,
                                       out=None,
                                       where=True),
                        np.logical_and(FFMC < 23.9,
                                       np.round(day_wind) >= 10.0,
                                       out=None,
                                       where=True)]
        fmoptions = [0.6838 - 0.0342 * FFMC,
                     0.547 - 0.0228 * FFMC
        ]
        fm = np.where(FFMC < 12,
                      np.exp(-0.108 * FFMC),
                      np.select(fmconditions,
                                fmoptions,
                                default=0.0)
        )
        fm = np.where(fm < 0,
                      0.0,
                      fm)
        cf = curing_factor
        return fw * fm * cf
    #print(f"The absolute FFMC breach count for today is {(FFMC > 101).sum()}")
    FFMC = 147.2772 * (101.0 - FFMC) / (59.5 + FFMC)
    stand_ROS = standing_grass_spread_ROS(day_wind, FFMC, curing_factor)
    mat_ROS = matted_grass_spread_ROS(day_wind, FFMC, curing_factor)
    ROS = (stand_ROS + mat_ROS) / 2
    ISI = ROS * 1.11
    
    return ISI
# end: calISI



def calBUI(DMC,DC):
    """
    Calculates today's Buildup Index

    PARAMETERS
    ----------
    DMC is the current day's Duff Moisture Code
    DC is the current day's Drought Code
    """
    U1 = 0.8 * DMC * DC / (DMC + 0.4 * DC)
    U2 = DMC - (1.0 - 0.8 * DC / (DMC + 0.4 * DC)) * (0.92 + pow(0.0114 * DMC, 1.7))
    U = np.where(DMC <= 0.4 * DC, U1, U2)
    U = np.where(U  < 0.0, 0.0, U)
    BUI = U
    return BUI
# end: calBUI


#https://connectsci.au/wf/article/32/8/1212/86700/Calculating-fire-danger-of-cured-grasslands-in
def calFWI(ISI, BUI):
    """
    Calculates today's Fire Weather Index (grassland formulation).

    PARAMETERS
    ----------
    ISI is the current day's Initial Spread Index (2-D numpy array)
    BUI is the current day's Buildup Index (2-D numpy array)
    """
    
    load = 0.3 #KNOB THIS IS THE MEASUREMENT OF kg/m2 that they were basing biomass off of 
    
    
    ros = ISI / 1.11                   
    GF  = 300.0 * load * ros             
    FWI  = np.where(GF > 100.0, 
                    np.log(GF / 60.0) / 0.14, 
                    GF / 25.0)
    return FWI
# end: calFWI



def DryingFactor(lat, Month):
    LfN = [-1.6, -1.6, -1.6, 0.9, 3.8, 5.8, 6.4, 5.0, 2.4, 0.4, -1.6, -1.6]
    LfS = [6.4, 5.0, 2.4, 0.4, -1.6, -1.6, -1.6, -1.6, -1.6, 0.9, 3.8, 5.8]

    LfN_month = LfN[Month]
    LfS_month = LfS[Month]
    retVal = np.where(lat>0,LfN_month,LfS_month) # revised based on GFWED code
    retVal = np.where(np.logical_and(lat>-15,lat<=15),1.39,retVal)  # Equatorial numbers

    return retVal
# end: DryingFactor


def daylength(dayOfYear, lat):
    """
    Forsythe et al., "A model comparison for daylength as a
    function of latitude and day of year", Ecological Modelling,
    1995.
    Parameters
    ----------
    dayOfYear : int
        The day of the year. 1 corresponds to 1st of January
        and 365 to 31st December (on a non-leap year).
    lat : float
        Latitude of the location in degrees. Positive values
        for north and negative for south.
    Returns
    -------
    d : float
        Daylength in hours.
    """
    latInRad = np.deg2rad(lat)
    declinationOfEarth = 23.45*np.sin(np.deg2rad(360.0*(283.0+dayOfYear)/365.0))
    hourAngle = np.rad2deg(np.arccos(-np.tan(latInRad) * np.tan(np.deg2rad(declinationOfEarth))))
    hourAngle = 2.0*hourAngle/15.0
    ckidx = -np.tan(latInRad) * np.tan(np.deg2rad(declinationOfEarth))
    hourAngle = np.where(ckidx<=-1.0,24.0,hourAngle)
    hourAngle = np.where(ckidx>=1.0,0.0,hourAngle)  

    return hourAngle
# end: daylength