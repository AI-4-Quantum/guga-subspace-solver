! Preprocessor macros used by the GUGA sources adapted from NECI (subset of NECI's
! src/macros.h, GPL-3, Copyright (c) 2013, Ali Alavi and the NECI contributors).
! Copyright (c) 2026 Werner Dobrautz (modifications and new code), GNU GPL v3.
#ifndef GSS_MACROS_H_
#define GSS_MACROS_H_

#define is_beta(orb) btest(orb, 0)
#define is_alpha(orb) (.not.is_beta(orb))
#define ab_pair(orb) (ieor(orb-1,1)+1)

#define getStepvalue(ilut,sOrb) int(ishft(iand(ilut((sOrb-1)/bn2_),ishft(3_n_int,2*mod((sOrb-1),bn2_))),-2*mod((sOrb-1),bn2_)))
#define isZero(ilut,sOrb) \
	(.not.(btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)).or.btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)+1)))
#define isOne(ilut,sOrb) (btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)).and.(.not.btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)+1)))
#define isTwo(ilut,sOrb) (btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)+1).and.(.not.btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_))))
#define isThree(ilut,sOrb) (btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)+1).and.btest(ilut((sOrb-1)/bn2_),2*mod(sOrb-1,bn2_)))

#ifdef DEBUG_
#define ASSERT(x) \
if (.not. (x)) then; \
 call stop_all (this_routine, "Assert fail in "//__FILE__); \
endif
#define debug_function_name(name) character(*), parameter :: this_routine = name
#else
#define ASSERT(x)
#define debug_function_name(name)
#endif

#define unused_var(x)

#define def_default(Var_, Var, Val) if(present(Var))then;Var_=Var;else;Var_=Val;endif

#endif
