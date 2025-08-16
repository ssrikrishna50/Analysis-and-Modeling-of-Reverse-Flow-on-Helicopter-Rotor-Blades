#|---------------------------------------------------------------------------------------|
#|Prequistics numpy,matplotlib,pandas,math, time-----------------------------------------|
#|install pandas and openxyl through terminal in python directory------------------------|
#|command to install, pip install pandas, pip install openpyxl---------------------------|

#/-----------------------/-----------------------------------------\---------------------\
#|.\./.\./.\./.\./.\./.\.|    HELICOPTER REVERSE FLOW SIMULATION   |.\./.\./.\./.\./.\./.|
#|.\./.\./.\./.\./.\./.\.|           DEVELOPED BY SURYA            |.\./.\./.\./.\./.\./.|
#\-----------------------\-----------------------------------------/---------------------/


#------------------------------------INITIATING THE ALGORTITHM--------------------------------------------------|
import numpy      as     np
import pandas     as     pd
from   matplotlib import pyplot as plt
from   math       import *
import time
#I N P U T - I N P U T - I N P U T - I N P U T - I N P U T - I N P U T - I N P U T - I N P U T 

#-----------------------------------PROPELLER INITIAL PARAMETERS------------------------------------------------|
rpm      = 1000                                                        # revolution per minute    RPM
omg      = rpm*((2*pi)/60)                                            # Omega Rad/sec            RPM*(2pi/60)
Nb       = 3                                                          # No of blades             nos
d        = 5                                                          # Blade diameter           m 
Rt       = d/2                                                        # Radius                   m
Rh       = 0.4                                                        # Hub radius               m
Ct       = 0.065                                                      # Tip Chord                m   // Linear Taper
Ch       = 0.125                                                      # Root Chord               m   // Linear Taper
BAR      = 4                                                          # Root Twist               deg // Linear Twist 
BAT      = 1                                                          # Tip Twist                deg // Linear Twist
IB       = (1/3*2*Rt*Rt)
#----------------------------------------INPUT PARAMETERS-------------------------------------------------------| 
Vinf     = 110                                                         # free stream velocity     m/s
Div      = 20                                                         # Blade division           nos
Inc      = (Rt-Rh)/Div                                                # Span increment           m (0.001m = 1mm)
Thrust   = 250*9.81                                                   # Design Thrust            m  

#----------------------------------------ATMOSPHERIC DATA-------------------------------------------------------|
rho      = 1.1549                                                     # Density of Air           kg/m3
mu       = 1.83*10**-5                                                # Dynamic Viscosity        Ns/m2
Temp     = 300                                                        # operating Temperature    k 
ao       = (1.4*287*Temp)**0.5                                        # Speed of Sound           m/s

#-----------------------------------------ROTOR PITCHES---------------------------------------------------------|
Theta_O  = 0.5                                                        # Collective Pitch         deg
Theta_S  = -1.0                                                       # Cyclic Pitch Fore|Aft    deg
Theta_C  = 4.0                                                        # Cyclic Pitch Side wards  deg
Beta_O   = degrees(asin((Rt*(Thrust/Nb))/(IB*omg**2)))                # Flap angle               deg
Beta_S   = 0                                                          # Flap cyclic angle Side   deg
Beta_C   = 0                                                          # Flap cyclic angle A & F  deg
Alpha_C  = 0                                                          # Rotor Shaft angle Side   deg
Alpha_S  = 1.0                                                        # Rotor Shaft angle A & F  deg
Psi      = 0                                                          # Psi angle                deg

#||||||||||||||||||||||||||||||||||||| P R O C E S S I N G ||||||||||||||||||||||||||||||||||||||||||||||||||||||
 
#----------------------------------ITERATIVE CALCULATION BEGINS-------------------------------------------------|

Vi           = sqrt(Thrust/(2*rho*(pi*Rt*Rt)))                        # Induced Velocity         m/s
A_T,A_Q,A_P,A_Psi =[],[],[],[]                                        # Array declaration 
A_Bc,A_Bs    = [],[]
To           = time.perf_counter()                                    # Marking Clock time 
sumT         = 0                                                      # Summation of time 
Pos          = 0                                                      # Blade Position initialization
Nos          = 0                                                      # Blade Number Initialization
k            = 1                                                      # Dummy Loop intialization
dTime        = 0
#================================================================================================================
while(k<2):
    To         = time.perf_counter()                                    # Marking Clock time
    Pos        = 0
    Nos        = 0
    Fx,Fy,Fz   = 0,0,0                                                    # Intializing Net Forces   N
    Bcount     = 0
    #RNos       = (omg*sumT*(180/pi))/360                                  # No of Rotation complterd by Ref Blade
    while(Psi<360):
    #============================================================================================================
    #while(Psi<=360):
        #Psi  = abs(floor(RNos)-RNos)*360 + Nos*(360/Nb)                   # Local Blade Position 
        #if(Psi>360):Psi=Psi-360                                           # Maintaining 0-360 range
        T,Q,P,D,Tb = 0,0,0,0,0                                              # Intializing T,Q,D,P
        R          = Rh                                                   # Reintialization of R
        #========================================================================================================
        while (R <=Rt):
            #-------------------------------------EVALUATING VARIABLES-------------------------------------------
            C        = round((((Ch-Ct)/(Rh-Rt))*(R-Rh))+Ch, ndigits=3)    # Chord Length                   m   Linear Taper
            Theta_tw = (((R-Rh)/(Rt-Rh))*(BAT-BAR))+BAR                   # Blade Twist                    deg Linear Twist
            Alpha    = abs(Alpha_S*cos(Psi*pi/180))+ abs(Alpha_C*sin(Psi*pi/180))# Shaft angle             deg
            TPP      = Alpha+(Beta_C*cos(Psi*pi/180))+(Beta_S*sin(Psi*pi/180)) # Tip path plane angle      deg
            VGi      = Vi*(1.2*(Vi+Vinf*sin(TPP))+Vinf*cos(TPP))/((4/3)*Vinf*cos(TPP))# Glauert Induced Velocity
            Beta     = Beta_O+(Beta_C*cos(Psi*pi/180))+(Beta_S*sin(Psi*pi/180))# Total Flap angle          deg
            Vrot     = (R*omg)                                            # Rotational Velocity            m/s
            Vt       = Vrot+((Vinf*cos(TPP*pi/180))*sin(Psi*pi/180))      # Tangential Velocity            m/s
            Vd       = (Vinf*sin(Beta*pi/180))*cos(Psi*pi/180)            # Downwash Velocity              m/s +db/dt
            Vp       = VGi+Vd+(Vinf*sin(TPP*pi/180))                      # Perpendicular Velocity         m/s
            Theta    = Theta_tw+Theta_O+(Theta_S*cos(Psi*pi/180))+(Theta_C*sin(Psi*pi/180)) # Total Blade angle     deg
            Phi      = atan((Vp**2+Vt**2)**0.5)                           # Phi angle                      deg
            AoA      = Theta - Phi                                        # Angle of Attack                deg
            Vr       = (Vp**2+Vt**2)**0.5                                 # Local Relative velocity        m/s
               
             
            if (Vt<0):                                                    # Detection of Reverse Flow
                #print("Reverse flow")
                AoA  = -AoA
                plt.scatter(R*cos((Psi-90)*pi/180),R*sin((Psi-90)*pi/180),color="red")
            elif(Vt>341):
                plt.scatter(R*cos((Psi-90)*pi/180),R*sin((Psi-90)*pi/180),color="blue") 
            else:
                plt.scatter(R*cos((Psi-90)*pi/180),R*sin((Psi-90)*pi/180),color="#2ddc00")
            #-----------------------------------------------------------------------------------------------
            dCL      = (-0.0002*AoA**3)-(0.0002*AoA**2)+(0.1137*AoA)+0.4767 # CL for NACA 4412 Airfoil
            dCD      = 0.0278*dCL**3 - 0.0441*dCL**2 + 0.0133*dCL + 0.0084  # CD for NACA 4412 Airfoil
            #dCL     = 5.75*(AoA*(pi/180)) 
            #dCD     = 0.0113+(1.25*(AoA*(pi/180))**2)

            #--------------------------------DATA PROCESSING------------------------------------------------
            dD       = 0.5*rho*C*Inc*Vr*Vr*dCD                            # Calculating section Drag force N
            dL       = 0.5*rho*C*Inc*Vr*Vr*dCL                            # Calculating section Lift force N
            dT       = (dL*cos((Phi+Alpha)*(pi/180)))-(dD*sin((Phi+Alpha)*(pi/180))) # Estimating Thrust   N 
            dU       = (dL*sin((Phi+Alpha)*(pi/180)))+(dD*cos((Phi+Alpha)*(pi/180))) # Estimating Torque   N
            dTb      = (dL*cos((Phi)*(pi/180)))-(dD*sin((Phi)*(pi/180)))

            T        = T+dT                                               # Thrust Increment               N
            Tb       = Tb+dTb
            D        = D+dU                                               # Drag   Increment               N
            Q        = Q+(dU*R)                                           # Torque Increment               N
            P        = P+(dU*R*Vt)                                        # Power  Increment               N
            R        = R+Inc                                              # Loop Increment /termination+
        #====================================================================================================
        print(Psi)
        if (Bcount==0):
            Bcount= Bcount+1
            Beta1 = abs(degrees((asin((Rt*Tb)/(IB*omg**2)))))
        elif (Bcount==1):
            Bcount= Bcount+1
            Beta2    = abs(degrees((asin((Rt*Tb)/(IB*omg**2))))) 
            Mat1     = np.array([[round(cos((Psi-(360/Nb))*(pi/180)),ndigits=3), round(sin((Psi-(360/Nb))*(pi/180)),ndigits=3)]
                                ,[round(cos(Psi*(pi/180)),ndigits=3)           , round(sin(Psi*(pi/180)),ndigits=3)]          ])        
            InvMat1  = np.linalg.inv(Mat1)
            Mat2     = np.array([[abs(Beta1-Beta_O)],[abs(Beta2-Beta_O)]])
            BetaR    = InvMat1@Mat2
            
        
        Fz  = Fz+(T*cos((TPP)*(pi/180)))                                       # Net Force on Z axis  N
        Fx  = Fx+(T*sin((TPP)*(pi/180))*cos(Psi*(pi/180)))+(D*cos((TPP)*(pi/180))*sin(Psi*(pi/180))) # Net Force on X axis  N
        Fy  = Fy+(T*sin((TPP)*(pi/180))*sin(Psi*(pi/180)))+(D*cos((TPP)*(pi/180))*cos(Psi*(pi/180))) # Net Force on Y axis  N
        

        A_T.append(Tb ) 
        A_Q.append(Q )
        A_P.append(Vr)

        #CQ.append(Q/(rho*((rpm/60)**2)*((d)**5)))
        #A_Psi.append(Psi)
        Psi  = Psi+20
        #Nos   = Nos+1
    #======================================================================================================
    
    #Beta_O   = degrees((Rt*(Fz/(cos(TPP*pi/180)*Nb)))/(IB*omg**2))        # Updated Flap angle     deg
    Betac   = abs(float(BetaR[0]))
    Betas   = abs(float(BetaR[1]))
    #Beta_C   = abs(((sin(Psi*(pi/180))/sin(360/Nb*(pi/180)))*Beta1)-(((sin(Psi-360/Nb)*(pi/180))/sin(360/Nb*(pi/180)))*Beta2))
    #Beta_S   = abs((-(cos(Psi*(pi/180))/sin(360/Nb*(pi/180)))*Beta1)+(((cos(Psi-360/Nb)*(pi/180))/sin(360/Nb*(pi/180)))*Beta2))

    #Beta1 = Beta_C*cos(Psi*(pi/180)+Beta_S*(Psi*(pi/180)))
    time.sleep(0.2)
    T1  = time.perf_counter()
    dTime= round(T1-To,   ndigits=2)
    sumT= round(sumT + dTime,ndigits=2)
    print(Fz,Fy,Fx,Beta_O,Betac,Betas)
    k   = k+1
#==========================================================================================================
plt.axis('scaled')
plt.show()