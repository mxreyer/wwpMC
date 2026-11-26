(1 - mj^2/(mk - qjk)^2)*(1 - mk/(3*(mk + qjk)) + 
   (2*mj^2*(2*mk^2 - 3*mk*qjk - qjk2))/(3*(mk - qjk)^2*(mk + qjk)^2)) - 
 (10*Log[mj/(-mk + qjk)])/3 + (2*mj^2*mk^2*(-3*mj^2 + sjk)*
   Log[(-2*mj^2*mk)/(mk*sjk - qjk*sjk)])/(3*(-mk + qjk)^3*(mk + qjk)^3) + 
 ((-5*Pi^2)/6 - 2*Pi*ArcTan[(mj*(2*mk^2 + sjk))/
      Sqrt[sjk^2*(mk^2 + sjk)*vjk^2]] + 
   2*ArcTan[(mj*(2*mk^2 + sjk))/Sqrt[sjk^2*(mk^2 + sjk)*vjk^2]]^2 - 
   4*Log[rho]^2 - 2*Log[rhoj]^2 - 4*PolyLog[2, -(rho/rhoj)] - 
   4*PolyLog[2, -(rho*rhoj)] - 
   8*Re[PolyLog[2, (-(mj*(2*mk^2 + sjk)) - I*sjk*Sqrt[mk^2 + sjk]*vjk)/
       (Sqrt[qjk2]*rho*sjk)]])/vjk
