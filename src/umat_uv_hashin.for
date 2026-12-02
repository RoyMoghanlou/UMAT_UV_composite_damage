      SUBROUTINE UMAT(STRESS,STATEV,DDSDDE,SSE,SPD,SCD,
     1 RPL,DDSDDT,DRPLDE,DRPLDT,
     2 STRAN,DSTRAN,TIME,DTIME,TEMP,DTEMP,PREDEF,DPRED,CMNAME,
     3 NDI,NSHR,NTENS,NSTATV,PROPS,NPROPS,COORDS,DROT,PNEWDT,
     4 CELENT,DFGRD0,DFGRD1,NOEL,NPT,LAYER,KSPT,JSTEP,KINC)
C
      INCLUDE 'ABA_PARAM.INC'
C
      CHARACTER*80 CMNAME
      DIMENSION STRESS(NTENS),STATEV(NSTATV),
     1 DDSDDE(NTENS,NTENS),DDSDDT(NTENS),DRPLDE(NTENS),
     2 STRAN(NTENS),DSTRAN(NTENS),TIME(2),PREDEF(1),DPRED(1),
     3 PROPS(NPROPS),COORDS(3),DROT(3,3),DFGRD0(3,3),DFGRD1(3,3),
     4 JSTEP(4)
C
C=======================================================================
C  UMAT : COUPLED UV PHOTO-DEGRADATION AND MECHANICAL DAMAGE
C         FOR FIBRE-REINFORCED POLYMER COMPOSITES (3-D SOLIDS)
C
C  Author  : [Your Name], [Your Institution]
C  Version : 2.3
C  Licence : see the LICENSE file distributed with this code
C  Docs    : see README.md for the full PROPS and SDV tables
C
C  MODEL SUMMARY
C  ---------------------------------------------------------------
C   - Orthotropic linear elasticity (nine engineering constants),
C     with a monotone Poisson scale-back if the compliance is not
C     positive definite.
C   - UV dose decaying exponentially with depth below the exposed
C     surface(s); photo-oxidation damage DUV = 1 - exp(-H(z)/Hc)
C     knocks down moduli, strengths and fracture energies.
C   - Hashin (1980) 3-D tensile initiation (fibre and matrix).
C   - Energy-based bilinear damage evolution with crack-band
C     regularisation (CELENT); shear damage d6 = 1-(1-d1)(1-d2).
C   - Optional Duvaut-Lions viscous regularisation of damage.
C   - Optional Hill (1948) plasticity with Ludwik hardening on the
C     effective stress, cutting-plane return mapping (SY0 > 0).
C   - Consistent elastic-damage-plastic tangent (unsymmetric).
C   - Elastic energy, plastic and damage dissipation for SSE/SPD/SCD.
C   - When the UV field is frozen (AGEFL=0) the degraded properties
C     and stiffness are computed once per point and cached in SDVs.
C
C  UNIT SYSTEM
C  ---------------------------------------------------------------
C  The routine is unit-agnostic: all hardcoded constants are
C  dimensionless or relative.  It runs in SI (Pa, m, s) or in N-mm-s
C  (MPa, mm, s) PROVIDED EVERY PROPS ENTRY USES THE SAME SYSTEM.
C  Subroutine UNITCK checks four dimensionless ratios on the first
C  call at each point and reports a likely mixed-unit deck.
C
C  SI -> N-mm-s CONVERSION (multiply the SI value by):
C    PROPS 1-9    E, G            Pa      -> MPa          1.D-6
C    PROPS 10-12  XT, YT, SL      Pa      -> MPa          1.D-6
C    PROPS 46     ST              Pa      -> MPa          1.D-6
C    PROPS 13     I0              W/m2    -> N/(mm s)     1.D-3
C    PROPS 17     Hc              J/m2    -> N/mm         1.D-3
C    PROPS 31,32  Gf1, Gf2        J/m2    -> N/mm         1.D-3
C    PROPS 16     delta           m       -> mm           1.D+3
C    PROPS 28-30  zsurf,zmid,hhalf m      -> mm           1.D+3
C    PROPS 35,36  sy0, K          Pa      -> MPa          1.D-6
C    PROPS 14,15,18-27,33,34,37-45,47      unchanged
C  Per-area quantities (I0, Hc, Gf) scale by 1.D-3, not by 1.D-6.
C
C  INPUT DECK REQUIREMENTS
C  ---------------------------------------------------------------
C    *USER MATERIAL, CONSTANTS=47
C    *DEPVAR
C    42
C    *STEP, UNSYMM=YES      (required with KTANG=1)
C
C  COMPILE-TIME SWITCHES
C    KTANG   1 consistent tangent (UNSYMM=YES) | 0 secant
C    KCACH0  1 cache the UV field when AGEFL=0 | 0 rebuild each call
C    KPCUT   1 cut the time step on large damage jumps | 0 off
C  With KCACH0=1 under NLGEOM the depth ZD is taken from the
C  coordinates at the first increment (appropriate for pre-aged
C  specimens).
C=======================================================================
C
      DIMENSION C0(9), ET(6), ELS(6), EPSP(6), SEFF(6)
      DIMENSION AN(6), V(6), GA(6), BR(6)
      PARAMETER (ZERO=0.D0, ONE=1.D0, TWO=2.D0, HALF=0.5D0,
     1           FLOORP=1.D-3, FLORGF=1.D-2,
     2           DMAXS=0.999D0, TOLS=1.D-12, DJUMP=0.2D0)
C
      PARAMETER (KTANG =1)
      PARAMETER (KCACH0=1)
      PARAMETER (KPCUT =0)
C
C---- 0. guards -------------------------------------------------------
      IF (NTENS.NE.6) THEN
         WRITE(7,*) '*** UV-UMAT requires NTENS=6. Got ',NTENS
         CALL XIT
      END IF
      IF (NPROPS.LT.47) THEN
         WRITE(7,*) '*** UV-UMAT requires 47 PROPS. Got ',NPROPS
         CALL XIT
      END IF
      IF (NSTATV.LT.42) THEN
         WRITE(7,*) '*** UV-UMAT requires 42 SDVs. Got ',NSTATV
         CALL XIT
      END IF
C
C---- 1. unpack PROPS -------------------------------------------------
      AGEFL = PROPS(25)
      ETAV  = PROPS(34)
      SY0   = PROPS(35)
C
      LPLAS = 0
      IF (SY0.GT.TOLS) LPLAS = 1
C
C     once-only diagnostic flags (SDV31)
      IDIAG = NINT(STATEV(31))
      IDA = MOD(IDIAG,2)
      IDS = MOD(IDIAG/2,2)
      IDR = MOD(IDIAG/4,2)
      IDU = MOD(IDIAG/8,2)
C
C---- 2/3/4. UV field, degraded properties, base stiffness ------------
C     Cached whenever the field is frozen (AGEFL=0) and already built.
      NEWC = 1
      IF (KCACH0.EQ.1 .AND. AGEFL.LT.0.5D0 .AND.
     1    STATEV(41).GT.0.5D0) NEWC = 0
C
      IF (NEWC.EQ.0) THEN
C        ---- FAST PATH: nothing transcendental, no inversion ----
         E1   = STATEV(5)
         E2   = STATEV(6)
         XTD  = STATEV(8)
         YTD  = STATEV(9)
         SLD  = STATEV(10)
         STD  = STATEV(12)
         GF1D = STATEV(28)
         GF2D = STATEV(29)
         C0(1) = STATEV(32)
         C0(2) = STATEV(33)
         C0(3) = STATEV(34)
         C0(4) = STATEV(35)
         C0(5) = STATEV(36)
         C0(6) = STATEV(37)
         C0(7) = STATEV(38)
         C0(8) = STATEV(39)
         C0(9) = STATEV(40)
      ELSE
C        ---- FULL PATH: UV field and degraded properties ----
         E1_0  = PROPS(1)
         E2_0  = PROPS(2)
         E3_0  = PROPS(3)
         XNU12 = PROPS(4)
         XNU13 = PROPS(5)
         XNU23 = PROPS(6)
         G12_0 = PROPS(7)
         G13_0 = PROPS(8)
         G23_0 = PROPS(9)
         XT_0  = PROPS(10)
         YT_0  = PROPS(11)
         SL_0  = PROPS(12)
         RI0   = PROPS(13)
         REFL  = PROPS(14)
         TEXP  = PROPS(15)
         DELTA = PROPS(16)
         HC    = PROPS(17)
         CKE1  = PROPS(18)
         CKE2  = PROPS(19)
         CKG12 = PROPS(20)
         CKG23 = PROPS(21)
         CKXT  = PROPS(22)
         CKYT  = PROPS(23)
         CKSL  = PROPS(24)
         RNSIDE= PROPS(26)
         RIDIR = PROPS(27)
         ZSURF = PROPS(28)
         ZMID  = PROPS(29)
         HHALF = PROPS(30)
         GF1T  = PROPS(31)
         GF2T  = PROPS(32)
         CKGF1 = PROPS(44)
         CKGF2 = PROPS(45)
         ST_0  = PROPS(46)
         CKST  = PROPS(47)
C        clamp knock-down coefficients to [0,1]
         CKE1  = MIN(MAX(CKE1 ,ZERO),ONE)
         CKE2  = MIN(MAX(CKE2 ,ZERO),ONE)
         CKG12 = MIN(MAX(CKG12,ZERO),ONE)
         CKG23 = MIN(MAX(CKG23,ZERO),ONE)
         CKXT  = MIN(MAX(CKXT ,ZERO),ONE)
         CKYT  = MIN(MAX(CKYT ,ZERO),ONE)
         CKSL  = MIN(MAX(CKSL ,ZERO),ONE)
         CKST  = MIN(MAX(CKST ,ZERO),ONE)
         CKGF1 = MIN(MAX(CKGF1,ZERO),ONE)
         CKGF2 = MIN(MAX(CKGF2,ZERO),ONE)
C        depth of this integration point
         ID = NINT(RIDIR)
         IF (ID.LT.1 .OR. ID.GT.3) ID = 3
         IF (NINT(RNSIDE).EQ.2) THEN
            ZD = HHALF - ABS(COORDS(ID) - ZMID)
         ELSE
            ZD = ABS(COORDS(ID) - ZSURF)
         END IF
         IF (ZD.LT.ZERO) ZD = ZERO
C        dose and photo-oxidation damage
         IF (AGEFL.GT.0.5D0) THEN
            TT = TIME(2) + DTIME
         ELSE
            TT = TEXP
         END IF
         HS  = (ONE-REFL)*RI0*TT
         HZ  = HS*EXP(-ZD/MAX(DELTA,1.D-30))
         DUV = ONE - EXP(-HZ/MAX(HC,1.D-30))
         IF (DUV.LT.ZERO) DUV = ZERO
         IF (DUV.GT.ONE ) DUV = ONE
C        degraded constants, strengths, toughnesses
         E1  = E1_0 *MAX(ONE-CKE1 *DUV, FLOORP)
         E2  = E2_0 *MAX(ONE-CKE2 *DUV, FLOORP)
         E3  = E3_0 *MAX(ONE-CKE2 *DUV, FLOORP)
         G12 = G12_0*MAX(ONE-CKG12*DUV, FLOORP)
         G13 = G13_0*MAX(ONE-CKG12*DUV, FLOORP)
         G23 = G23_0*MAX(ONE-CKG23*DUV, FLOORP)
         XTD = XT_0 *MAX(ONE-CKXT *DUV, FLOORP)
         YTD = YT_0 *MAX(ONE-CKYT *DUV, FLOORP)
         SLD = SL_0 *MAX(ONE-CKSL *DUV, FLOORP)
         STD = ST_0 *MAX(ONE-CKST *DUV, FLOORP)
         GF1D = GF1T*MAX(ONE-CKGF1*DUV, FLORGF)
         GF2D = GF2T*MAX(ONE-CKGF2*DUV, FLORGF)
C        base stiffness, with the monotone Poisson scale-back
         CALL ORTHO9(E1,E2,E3,XNU12,XNU13,XNU23,G12,G13,G23,C0,IADM)
         IF (IADM.NE.0 .AND. IDA.EQ.0) THEN
            WRITE(7,*) '*** UV-UMAT: Poisson scale-back, elem ',NOEL
            IDA = 1
         END IF
C        ---- once-only unit-consistency self-check (see UNITCK) ----
         IF (IDU.EQ.0) THEN
            CALL UNITCK(DELTA,CELENT,XTD,E1,GF1D,HS,HC,NOEL,IWU)
            IF (IWU.NE.0) IDU = 1
         END IF
      END IF
C
C---- 5. load-driven damage state -------------------------------------
      D1   = STATEV(13)
      D2   = STATEV(14)
      DV1  = STATEV(16)
      DV2  = STATEV(17)
      DV6  = STATEV(18)
      DV1O = DV1
      DV2O = DV2
      DV6O = DV6
C
C---- 6. total strain -------------------------------------------------
      ET(1) = STRAN(1) + DSTRAN(1)
      ET(2) = STRAN(2) + DSTRAN(2)
      ET(3) = STRAN(3) + DSTRAN(3)
      ET(4) = STRAN(4) + DSTRAN(4)
      ET(5) = STRAN(5) + DSTRAN(5)
      ET(6) = STRAN(6) + DSTRAN(6)
C
C---- 7. plastic return map (skipped entirely when SY0 <= 0) ----------
      WPINC = ZERO
      LPACT = 0
      HPRIM = ZERO
      NITER = 0
      IF (LPLAS.EQ.1) THEN
         EPSP(1) = STATEV(20)
         EPSP(2) = STATEV(21)
         EPSP(3) = STATEV(22)
         EPSP(4) = STATEV(23)
         EPSP(5) = STATEV(24)
         EPSP(6) = STATEV(25)
         PEQ = STATEV(26)
         WPL = STATEV(27)
         CALL PLAS9(C0,ET,EPSP,PEQ,SY0,PROPS(36),PROPS(37),
     1              PROPS(38),PROPS(39),PROPS(40),
     2              PROPS(41),PROPS(42),PROPS(43),
     3              SEFF,WPINC,AN,HPRIM,LPACT,ICONV,NITER)
         IF (ICONV.NE.0) THEN
            IF (IDR.EQ.0) THEN
               WRITE(7,*) '*** UV-UMAT: return map failed, elem ',NOEL
               IDR = 1
            END IF
            PNEWDT = MIN(PNEWDT,HALF)
         END IF
         DO I=1,6
            ELS(I) = ET(I) - EPSP(I)
         END DO
         WPL = WPL + WPINC
      ELSE
         DO I=1,6
            ELS(I) = ET(I)
         END DO
         SEFF(1) = C0(1)*ELS(1) + C0(4)*ELS(2) + C0(5)*ELS(3)
         SEFF(2) = C0(4)*ELS(1) + C0(2)*ELS(2) + C0(6)*ELS(3)
         SEFF(3) = C0(5)*ELS(1) + C0(6)*ELS(2) + C0(3)*ELS(3)
         SEFF(4) = C0(7)*ELS(4)
         SEFF(5) = C0(8)*ELS(5)
         SEFF(6) = C0(9)*ELS(6)
      END IF
C
C---- 8. HASHIN (1980) tensile initiation indices ---------------------
C     Abaqus order (11,22,33,12,13,23):
C       SEFF(4)=s12, SEFF(5)=s13 -> longitudinal shear, strength SLd
C       SEFF(6)=s23              -> transverse   shear, strength STd
      RXT2 = ONE/(XTD*XTD)
      RYT2 = ONE/(YTD*YTD)
      RSL2 = ONE/(SLD*SLD)
      RST2 = ONE/(STD*STD)
      SHL2 = SEFF(4)*SEFF(4) + SEFF(5)*SEFF(5)
C     -- fibre tension --
      F1 = ZERO
      IF (SEFF(1).GT.ZERO) F1 = SEFF(1)*SEFF(1)*RXT2 + SHL2*RSL2
C     -- matrix tension --
      TR23 = SEFF(2) + SEFF(3)
      F2 = ZERO
      IF (TR23.GT.ZERO) THEN
         F2 = TR23*TR23*RYT2
     1      + (SEFF(6)*SEFF(6) - SEFF(2)*SEFF(3))*RST2
     2      + SHL2*RSL2
         F2 = MAX(F2,ZERO)
      END IF
C
C---- 9. damage evolution (energy-based, crack-band, local Gf) --------
C     DAMEV also returns dD/dF for the consistent tangent; it is zero
C     unless that mode is actively loading this increment.
      DD1 = ZERO
      DD2 = ZERO
      ISN = 0
      IF (F1.GT.ONE .AND. D1.LT.DMAXS) THEN
         CALL DAMEV(F1,XTD,GF1D,CELENT,E1,D1,DMAXS,DD1,ISN1)
         ISN = ISN + ISN1
      END IF
      IF (F2.GT.ONE .AND. D2.LT.DMAXS) THEN
         CALL DAMEV(F2,YTD,GF2D,CELENT,E2,D2,DMAXS,DD2,ISN2)
         ISN = ISN + ISN2
      END IF
      IF (ISN.NE.0 .AND. IDS.EQ.0) THEN
         WRITE(7,*) '*** UV-UMAT: snap-back guard, refine mesh, el ',
     1              NOEL
         IDS = 1
      END IF
C
C---- 10. Duvaut-Lions regularisation ; derived shear damage ----------
      IF (ETAV.GT.TOLS) THEN
         FAC = DTIME/(ETAV + DTIME)
      ELSE
         FAC = ONE
      END IF
      DV1 = DV1 + FAC*(D1-DV1)
      DV2 = DV2 + FAC*(D2-DV2)
      IF (DV1.GT.DMAXS) THEN
         DV1 = DMAXS
         DD1 = ZERO
      END IF
      IF (DV2.GT.DMAXS) THEN
         DV2 = DMAXS
         DD2 = ZERO
      END IF
      A1 = ONE - DV1
      A2 = ONE - DV2
C     d6 = 1 - (1-d1)(1-d2)  ->  a6 = a1*a2   (Abaqus / Lapczyk)
      A6  = A1*A2
      CH6 = ONE
      IF (A6.LT.ONE-DMAXS) THEN
         A6  = ONE - DMAXS
         CH6 = ZERO
      END IF
      DV6 = ONE - A6
      D6  = MIN(ONE - (ONE-D1)*(ONE-D2), DMAXS)
C
      IF (KPCUT.EQ.1) THEN
         IF (MAX(DV1-DV1O,DV2-DV2O).GT.DJUMP) PNEWDT = MIN(PNEWDT,HALF)
      END IF
C
C---- 11. stress, assembled ONCE, sparsely ---------------------------
      P1 = C0(1)*ELS(1)
      P2 = C0(4)*ELS(2)
      P3 = C0(5)*ELS(3)
      Q1 = C0(4)*ELS(1)
      Q2 = C0(2)*ELS(2)
      Q3 = C0(6)*ELS(3)
      T1 = C0(5)*ELS(1)
      T2 = C0(6)*ELS(2)
      T3 = C0(3)*ELS(3)
      S4 = C0(7)*ELS(4)
      S5 = C0(8)*ELS(5)
      S6 = C0(9)*ELS(6)
C
      STRESS(1) = A1*(P1 + A2*(P2+P3))
      STRESS(2) = A2*(A1*Q1 + Q2 + Q3)
      STRESS(3) = A2*(A1*T1 + T2 + T3)
      STRESS(4) = A6*S4
      STRESS(5) = A6*S5
      STRESS(6) = A2*S6
C
C---- 12. Jacobian ----------------------------------------------------
      DO I=1,6
         DO J=1,6
            DDSDDE(I,J) = ZERO
         END DO
      END DO
      DDSDDE(1,1) = A1*C0(1)
      DDSDDE(2,2) = A2*C0(2)
      DDSDDE(3,3) = A2*C0(3)
      DDSDDE(1,2) = A1*A2*C0(4)
      DDSDDE(2,1) = DDSDDE(1,2)
      DDSDDE(1,3) = A1*A2*C0(5)
      DDSDDE(3,1) = DDSDDE(1,3)
      DDSDDE(2,3) = A2*C0(6)
      DDSDDE(3,2) = DDSDDE(2,3)
      DDSDDE(4,4) = A6*C0(7)
      DDSDDE(5,5) = A6*C0(8)
      DDSDDE(6,6) = A2*C0(9)
C
C     ---- elastoplastic coupling ----
C     Plasticity lives on the undamaged skeleton, so
C        dSEFF/deps = C0 - W (x) W / DENP ,   W = C0:N
C        deps_e/deps = I - N (x) W / DENP
C     giving the unsymmetric rank-one  Cd - (Cd:N) (x) W / DENP.
C     W and DENP are reused by the damage terms below, whose driving
C     indices are also differentiated through Cep, not through C0.
      RDEN = ZERO
      IF (LPACT.EQ.1) THEN
         W1 = C0(1)*AN(1) + C0(4)*AN(2) + C0(5)*AN(3)
         W2 = C0(4)*AN(1) + C0(2)*AN(2) + C0(6)*AN(3)
         W3 = C0(5)*AN(1) + C0(6)*AN(2) + C0(3)*AN(3)
         W4 = C0(7)*AN(4)
         W5 = C0(8)*AN(5)
         W6 = C0(9)*AN(6)
         DENP = HPRIM + AN(1)*W1 + AN(2)*W2 + AN(3)*W3
     1                + AN(4)*W4 + AN(5)*W5 + AN(6)*W6
         IF (DENP.GT.TOLS) THEN
            RDEN = ONE/DENP
            V(1) = DDSDDE(1,1)*AN(1)+DDSDDE(1,2)*AN(2)
     1            +DDSDDE(1,3)*AN(3)
            V(2) = DDSDDE(2,1)*AN(1)+DDSDDE(2,2)*AN(2)
     1            +DDSDDE(2,3)*AN(3)
            V(3) = DDSDDE(3,1)*AN(1)+DDSDDE(3,2)*AN(2)
     1            +DDSDDE(3,3)*AN(3)
            V(4) = DDSDDE(4,4)*AN(4)
            V(5) = DDSDDE(5,5)*AN(5)
            V(6) = DDSDDE(6,6)*AN(6)
            BR(1) = W1
            BR(2) = W2
            BR(3) = W3
            BR(4) = W4
            BR(5) = W5
            BR(6) = W6
            DO I=1,6
               VI = V(I)*RDEN
               DO J=1,6
                  DDSDDE(I,J) = DDSDDE(I,J) - VI*BR(J)
               END DO
            END DO
            V(1) = W1
            V(2) = W2
            V(3) = W3
            V(4) = W4
            V(5) = W5
            V(6) = W6
         END IF
      END IF
C
C     ---- consistent damage terms (one rank-one per active mode) ----
C     sigma = C(A1,A2):eps_e with A6 = A1*A2, so only two independent
C     damage variables enter.  dA_i/deps = -FAC (dD_i/dF_i)(dF_i/deps),
C     and dF_i/deps = (dF_i/dSEFF) : Cep.
      IF (KTANG.EQ.1 .AND. (DD1+DD2).GT.ZERO) THEN
C        ---- mode 1 : fibre tension ----
         IF (DD1.GT.ZERO) THEN
            GA(1) = P1 + A2*(P2+P3)
            GA(2) = A2*Q1
            GA(3) = A2*T1
            GA(4) = CH6*A2*S4
            GA(5) = CH6*A2*S5
            GA(6) = ZERO
            BR(1) = TWO*SEFF(1)*RXT2
            BR(2) = ZERO
            BR(3) = ZERO
            BR(4) = TWO*SEFF(4)*RSL2
            BR(5) = TWO*SEFF(5)*RSL2
            BR(6) = ZERO
            CALL CPROJ(C0,BR,V,RDEN)
            CALL RNK1(DDSDDE,GA,BR,FAC*DD1)
         END IF
C        ---- mode 2 : matrix tension ----
         IF (DD2.GT.ZERO) THEN
            GA(1) = A1*(P2+P3)
            GA(2) = A1*Q1 + Q2 + Q3
            GA(3) = A1*T1 + T2 + T3
            GA(4) = CH6*A1*S4
            GA(5) = CH6*A1*S5
            GA(6) = S6
            TY = TWO*TR23*RYT2
            BR(1) = ZERO
            BR(2) = TY - SEFF(3)*RST2
            BR(3) = TY - SEFF(2)*RST2
            BR(4) = TWO*SEFF(4)*RSL2
            BR(5) = TWO*SEFF(5)*RSL2
            BR(6) = TWO*SEFF(6)*RST2
            CALL CPROJ(C0,BR,V,RDEN)
            CALL RNK1(DDSDDE,GA,BR,FAC*DD2)
         END IF
      END IF
C
C---- 13. energies ----------------------------------------------------
C     The nine quadratic products eps_e(i)*C0(ij)*eps_e(j) are gathered
C     once; the elastic energy and the damage dissipation are then
C        SSE  = 1/2 eps_e:C(A):eps_e
C        dY   = 1/2 eps_e:(C_old - C_new):eps_e   >= 0
      SA = C0(1)*ELS(1)*ELS(1)
      SB = C0(2)*ELS(2)*ELS(2) + C0(3)*ELS(3)*ELS(3)
     1   + TWO*C0(6)*ELS(2)*ELS(3) + C0(9)*ELS(6)*ELS(6)
      SC = TWO*(C0(4)*ELS(1)*ELS(2) + C0(5)*ELS(1)*ELS(3))
      SD = C0(7)*ELS(4)*ELS(4) + C0(8)*ELS(5)*ELS(5)
C
      SSE = HALF*(A1*SA + A2*SB + A1*A2*SC + A6*SD)
      SPD = SPD + WPINC
C
      A1O = ONE - DV1O
      A2O = ONE - DV2O
      A6O = ONE - DV6O
      DDIS = HALF*((A1O-A1)*SA + (A2O-A2)*SB
     1           + (A1O*A2O-A1*A2)*SC + (A6O-A6)*SD)
      IF (DDIS.LT.ZERO) DDIS = ZERO
      SCD = SCD + DDIS
C
C---- 14. store state -------------------------------------------------
      IF (NEWC.EQ.1) THEN
         STATEV(1)  = DUV
         STATEV(2)  = HS
         STATEV(3)  = HZ
         STATEV(4)  = ZD
         STATEV(5)  = E1
         STATEV(6)  = E2
         STATEV(7)  = G12
         STATEV(8)  = XTD
         STATEV(9)  = YTD
         STATEV(10) = SLD
         STATEV(11) = G23
         STATEV(12) = STD
         STATEV(28) = GF1D
         STATEV(29) = GF2D
         STATEV(32) = C0(1)
         STATEV(33) = C0(2)
         STATEV(34) = C0(3)
         STATEV(35) = C0(4)
         STATEV(36) = C0(5)
         STATEV(37) = C0(6)
         STATEV(38) = C0(7)
         STATEV(39) = C0(8)
         STATEV(40) = C0(9)
         STATEV(41) = ONE
      END IF
C
      STATEV(13) = D1
      STATEV(14) = D2
      STATEV(15) = D6
      STATEV(16) = DV1
      STATEV(17) = DV2
      STATEV(18) = DV6
      STATEV(19) = MAX(F1,F2)
      IF (LPLAS.EQ.1) THEN
         STATEV(20) = EPSP(1)
         STATEV(21) = EPSP(2)
         STATEV(22) = EPSP(3)
         STATEV(23) = EPSP(4)
         STATEV(24) = EPSP(5)
         STATEV(25) = EPSP(6)
         STATEV(26) = PEQ
         STATEV(27) = WPL
      END IF
      STATEV(30) = STATEV(30) + DDIS
      STATEV(31) = DBLE(IDA + 2*IDS + 4*IDR + 8*IDU)
      STATEV(42) = DBLE(NITER)
C
      RETURN
      END
C
C=======================================================================
C  Helper : orthotropic stiffness returned as its 9 non-zeros
C           C(1..9) = C11 C22 C33 C12 C13 C23 C44 C55 C66
C  If the compliance determinant is too small, the Poisson ratios are
C  scaled down by 0.9 per pass (max 80 passes).  IADM=1 if this fired.
C=======================================================================
      SUBROUTINE ORTHO9(E1,E2,E3,XNU12,XNU13,XNU23,G12,G13,G23,C,IADM)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION C(9)
      PARAMETER (ZERO=0.D0, ONE=1.D0, TWO=2.D0, DMINF=5.D-2)
      IADM = 0
      BETA = ONE
      DO 10 K=1,80
         V12 = BETA*XNU12
         V13 = BETA*XNU13
         V23 = BETA*XNU23
         V21 = V12*E2/MAX(E1,1.D-20)
         V31 = V13*E3/MAX(E1,1.D-20)
         V32 = V23*E3/MAX(E2,1.D-20)
         DEL = ONE - V12*V21 - V23*V32 - V13*V31
     1             - TWO*V21*V32*V13
         IF (DEL.GT.DMINF) GO TO 20
         IADM = 1
         BETA = 0.9D0*BETA
   10 CONTINUE
   20 CONTINUE
      DEL = DEL / MAX(E1*E2*E3, 1.D-30)
      R23 = ONE/(E2*E3*DEL)
      R13 = ONE/(E1*E3*DEL)
      R12 = ONE/(E1*E2*DEL)
      C(1) = (ONE - V23*V32)*R23
      C(2) = (ONE - V13*V31)*R13
      C(3) = (ONE - V12*V21)*R12
      C(4) = (V21 + V31*V23)*R23
      C(5) = (V31 + V21*V32)*R23
      C(6) = (V32 + V12*V31)*R13
      C(7) = G12
      C(8) = G13
      C(9) = G23
      RETURN
      END
C
C=======================================================================
C  Helper : energy-based bilinear damage with crack-band (CELENT)
C  regularisation:
C     D = DELF*(R-1)/(R*(DELF-DEL0)) ,  R = sqrt(F)
C  with DEL0 = X0*CL/E and DELF = 2*Gf/X0.
C  Also returns dD/dF = DELF / (2 R^3 (DELF-DEL0)) for the consistent
C  tangent (zero unless the mode is actively loading).
C  ISNAP = 1 if DELF <= DEL0 (snap-back; element too large).
C=======================================================================
      SUBROUTINE DAMEV(F, X0, GF, CL, EMOD, D, DMAX, DDDF, ISNAP)
      INCLUDE 'ABA_PARAM.INC'
      PARAMETER (ZERO=0.D0, ONE=1.D0, TWO=2.D0)
C
      DDDF  = ZERO
      ISNAP = 0
      IF (F.LE.ONE)   RETURN
      IF (D.GE.DMAX)  RETURN
      IF (X0.LE.ZERO) RETURN
C
      DEL0 = X0*CL/MAX(EMOD,1.D-20)
      DELF = TWO*GF/MAX(X0,1.D-20)
      IF (DELF.LE.DEL0) THEN
         ISNAP = 1
         DELF  = 1.001D0*DEL0
      END IF
C
      R   = SQRT(F)
      RDF = ONE/(DELF-DEL0)
      DTR = DELF*(R-ONE)*RDF/R
      IF (DTR.GE.DMAX) THEN
         D = DMAX
         RETURN
      END IF
      IF (DTR.GT.D) THEN
         D    = DTR
         DDDF = DELF*RDF/(TWO*R*R*R)
      END IF
      RETURN
      END
C
C=======================================================================
C  Helper : BR <- Cep : BR, with Cep = C0 - W (x) W / DENP.
C  RDEN = 1/DENP (zero when the point is not yielding, in which case
C  this reduces to BR <- C0 : BR).  C0 is symmetric, so no transpose
C  bookkeeping is needed.
C=======================================================================
      SUBROUTINE CPROJ(C0,BR,W,RDEN)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION C0(9), BR(6), W(6)
      PARAMETER (ZERO=0.D0)
      B1 = C0(1)*BR(1) + C0(4)*BR(2) + C0(5)*BR(3)
      B2 = C0(4)*BR(1) + C0(2)*BR(2) + C0(6)*BR(3)
      B3 = C0(5)*BR(1) + C0(6)*BR(2) + C0(3)*BR(3)
      B4 = C0(7)*BR(4)
      B5 = C0(8)*BR(5)
      B6 = C0(9)*BR(6)
      IF (RDEN.GT.ZERO) THEN
         SW = (W(1)*BR(1)+W(2)*BR(2)+W(3)*BR(3)
     1        +W(4)*BR(4)+W(5)*BR(5)+W(6)*BR(6))*RDEN
         B1 = B1 - SW*W(1)
         B2 = B2 - SW*W(2)
         B3 = B3 - SW*W(3)
         B4 = B4 - SW*W(4)
         B5 = B5 - SW*W(5)
         B6 = B6 - SW*W(6)
      END IF
      BR(1) = B1
      BR(2) = B2
      BR(3) = B3
      BR(4) = B4
      BR(5) = B5
      BR(6) = B6
      RETURN
      END
C
C=======================================================================
C  Helper : rank-one update   A  <-  A - f * g (x) b
C=======================================================================
      SUBROUTINE RNK1(A,G,B,F)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION A(6,6), G(6), B(6)
      PARAMETER (ZERO=0.D0)
      DO I=1,6
         GI = F*G(I)
         IF (GI.NE.ZERO) THEN
            DO J=1,6
               A(I,J) = A(I,J) - GI*B(J)
            END DO
         END IF
      END DO
      RETURN
      END
C
C=======================================================================
C  Helper : Hill (1948) / von Mises plasticity with isotropic Ludwik
C  hardening R(p) = SY0 + HK*p**HN, cutting-plane return mapping
C  (Ortiz and Simo 1986) on the effective stress SEFF = C0:(eps-eps_p).
C  Yield ratios <= 0 default to 1 (von Mises).  The loop exits when
C  the yield function is below 1.D-6*SY0.  AN (flow direction) and
C  HPRIM (hardening slope) are returned for the consistent tangent.
C  ICONV: 0 = converged, 1 = iteration cap (NITMAX) reached.
C=======================================================================
      SUBROUTINE PLAS9(C0,ET,EPSP,PEQ,SY0,HK,HN,
     1                 RY11,RY22,RY33,RY12,RY13,RY23,
     2                 SEFF,WPINC,AN,HPRIM,LPACT,ICONV,NITER)
      INCLUDE 'ABA_PARAM.INC'
      DIMENSION C0(9),ET(6),EPSP(6),SEFF(6),AN(6),ANC(6)
      PARAMETER (ZERO=0.D0, ONE=1.D0, TWO=2.D0, HALF=0.5D0)
      PARAMETER (NITMAX=30)
C
      LPACT = 0
      ICONV = 1
      WPINC = ZERO
      HPRIM = ZERO
      NITER = 0
      DO I=1,6
         AN(I) = ZERO
      END DO
C
C---- trial effective stress (sparse) ---------------------------------
      EE1 = ET(1)-EPSP(1)
      EE2 = ET(2)-EPSP(2)
      EE3 = ET(3)-EPSP(3)
      SEFF(1) = C0(1)*EE1 + C0(4)*EE2 + C0(5)*EE3
      SEFF(2) = C0(4)*EE1 + C0(2)*EE2 + C0(6)*EE3
      SEFF(3) = C0(5)*EE1 + C0(6)*EE2 + C0(3)*EE3
      SEFF(4) = C0(7)*(ET(4)-EPSP(4))
      SEFF(5) = C0(8)*(ET(5)-EPSP(5))
      SEFF(6) = C0(9)*(ET(6)-EPSP(6))
C
C---- Hill constants (yield ratios <= 0 default to 1) -----------------
      R11 = RY11
      R22 = RY22
      R33 = RY33
      R12 = RY12
      R13 = RY13
      R23 = RY23
      IF (R11.LE.ZERO) R11 = ONE
      IF (R22.LE.ZERO) R22 = ONE
      IF (R33.LE.ZERO) R33 = ONE
      IF (R12.LE.ZERO) R12 = ONE
      IF (R13.LE.ZERO) R13 = ONE
      IF (R23.LE.ZERO) R23 = ONE
      FH = HALF*(ONE/R22**2 + ONE/R33**2 - ONE/R11**2)
      GH = HALF*(ONE/R33**2 + ONE/R11**2 - ONE/R22**2)
      HH = HALF*(ONE/R11**2 + ONE/R22**2 - ONE/R33**2)
      PN = 1.5D0/R12**2
      PM = 1.5D0/R13**2
      PL = 1.5D0/R23**2
C
C---- hardening branch, selected once --------------------------------
C     0 perfectly plastic | 1 linear (HN=1) | 2 constant (HN=0)
C     3 general power
      KHRD = 3
      IF (ABS(HK).LE.1.D-30)                     KHRD = 0
      IF (KHRD.EQ.3 .AND. ABS(HN-ONE).LT.1.D-12) KHRD = 1
      IF (KHRD.EQ.3 .AND. ABS(HN)    .LT.1.D-12) KHRD = 2
      TOLY = 1.D-6*SY0
C
      DO 100 ITER=1,NITMAX
         NITER = ITER
         D12 = SEFF(1)-SEFF(2)
         D23 = SEFF(2)-SEFF(3)
         D31 = SEFF(3)-SEFF(1)
         SEQ2 = FH*D23*D23 + GH*D31*D31 + HH*D12*D12
     1        + TWO*PN*SEFF(4)*SEFF(4) + TWO*PM*SEFF(5)*SEFF(5)
     2        + TWO*PL*SEFF(6)*SEFF(6)
         SEQ = SQRT(MAX(SEQ2,1.D-30))
C
         PP = MAX(PEQ,1.D-12)
         IF (KHRD.EQ.0) THEN
            RH    = SY0
            HPRIM = ZERO
         ELSE IF (KHRD.EQ.1) THEN
            RH    = SY0 + HK*PP
            HPRIM = HK
         ELSE IF (KHRD.EQ.2) THEN
            RH    = SY0 + HK
            HPRIM = ZERO
         ELSE
            PWR   = PP**HN
            RH    = SY0 + HK*PWR
            HPRIM = HN*HK*PWR/PP
         END IF
         IF (HPRIM.LT.ZERO) HPRIM = ZERO
C
         FYLD = SEQ - RH
         IF (FYLD.LE.TOLY) THEN
            ICONV = 0
            GO TO 200
         END IF
         LPACT = 1
C
         RSEQ  = ONE/SEQ
         AN(1) = ( HH*D12 - GH*D31)*RSEQ
         AN(2) = ( FH*D23 - HH*D12)*RSEQ
         AN(3) = ( GH*D31 - FH*D23)*RSEQ
         AN(4) = TWO*PN*SEFF(4)*RSEQ
         AN(5) = TWO*PM*SEFF(5)*RSEQ
         AN(6) = TWO*PL*SEFF(6)*RSEQ
C
         ANC(1) = C0(1)*AN(1) + C0(4)*AN(2) + C0(5)*AN(3)
         ANC(2) = C0(4)*AN(1) + C0(2)*AN(2) + C0(6)*AN(3)
         ANC(3) = C0(5)*AN(1) + C0(6)*AN(2) + C0(3)*AN(3)
         ANC(4) = C0(7)*AN(4)
         ANC(5) = C0(8)*AN(5)
         ANC(6) = C0(9)*AN(6)
C
         DEN = HPRIM
         DO I=1,6
            DEN = DEN + AN(I)*ANC(I)
         END DO
         DLAM = FYLD/MAX(DEN,1.D-30)
C
         DO I=1,6
            WPINC   = WPINC + SEFF(I)*DLAM*AN(I)
            EPSP(I) = EPSP(I) + DLAM*AN(I)
            SEFF(I) = SEFF(I) - DLAM*ANC(I)
         END DO
         PEQ = PEQ + DLAM
  100 CONTINUE
  200 CONTINUE
      RETURN
      END
C
C=======================================================================
C  Helper : once-only unit-consistency / sanity check.
C
C  The four ratios below are dimensionless, so they take the same
C  value in SI and in N-mm-s.  A value outside its window indicates
C  that one PROPS group is probably in the wrong unit system.
C
C    R1 = delta / CELENT            mesh resolution of the UV gradient
C         window 5e-2 .. 1e4 (wide, to allow graded meshes).
C    R2 = X0 / E                    strain at damage initiation
C         window 1e-4 .. 0.2.
C    R3 = 2*E*Gf/(X0^2*CELENT) = 2*l_ch/CELENT
C         window 2 .. 1e5.  Below 2 means snap-back.
C    R4 = Hs / Hc                   advisory only, window 1e-3 .. 1e3
C
C  IWARN = 1 if R1, R2 or R3 is outside its window.
C=======================================================================
      SUBROUTINE UNITCK(DELTA,CL,X0,EMOD,GF,HS,HC,NOEL,IWARN)
      INCLUDE 'ABA_PARAM.INC'
      PARAMETER (ZERO=0.D0, TWO=2.D0)
C
      IWARN = 0
      IF (CL.LE.ZERO .OR. EMOD.LE.ZERO .OR. X0.LE.ZERO) RETURN
C
      R1 = DELTA/CL
      R2 = X0/EMOD
      R3 = TWO*EMOD*GF/(X0*X0*CL)
      R4 = ZERO
      IF (HC.GT.ZERO) R4 = HS/HC
C
      IF (R1.LT.5.D-2 .OR. R1.GT.1.D4)  IWARN = 1
      IF (R2.LT.1.D-4 .OR. R2.GT.2.D-1) IWARN = 1
      IF (R3.LT.TWO   .OR. R3.GT.1.D5)  IWARN = 1
C
      IF (IWARN.NE.0) THEN
         WRITE(7,*) '*************************************************'
         WRITE(7,*) '*** UV-UMAT UNIT / SANITY CHECK FAILED         ***'
         WRITE(7,*) '*** first at element ',NOEL
         WRITE(7,*) '*** these ratios are DIMENSIONLESS: the same   ***'
         WRITE(7,*) '*** number in SI and in N-mm-s.  One outside   ***'
         WRITE(7,*) '*** its window means a PROPS group is in the   ***'
         WRITE(7,*) '*** wrong unit system.                         ***'
         WRITE(7,*) '  delta/CELENT      = ',R1,'  window 5e-2 .. 1e4'
         WRITE(7,*) '  X0/E              = ',R2,'  window 1e-4 .. 0.2'
         WRITE(7,*) '  2*l_ch/CELENT     = ',R3,'  window 2 .. 1e5'
         WRITE(7,*) '  Hs/Hc (advisory)  = ',R4,'  window 1e-3 .. 1e3'
         WRITE(7,*) '*** SI -> N-mm-s : E,X x1e-6 | delta,z,h x1e3  ***'
         WRITE(7,*) '***                I0,Hc,Gf x1e-3 | k,nu same  ***'
         WRITE(7,*) '*************************************************'
      END IF
C
      RETURN
      END
