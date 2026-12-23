import pathlib, sys
path = pathlib.Path(sys.argv[1])
lines = path.read_text().splitlines()

def find_eq(text, start=0):
    for i in range(start, len(lines)):
        if lines[i].strip() == text:
            return i
    raise AssertionError(f"not found eq: {text!r}")

def find_contains(text, start=0):
    for i in range(start, len(lines)):
        if text in lines[i]:
            return i
    raise AssertionError(f"not found contains: {text!r}")

def insert_after(i, newlines):
    lines[i+1:i+1] = newlines

def insert_before(i, newlines):
    lines[i:i] = newlines

# ---- E1 declarations ----
i = find_contains("real*8 sa(mp,mp),ampl(mp)")
insert_after(i, ["        real*8 beefv(mp),etb(mp),jtb(mp),quasiin,quasiout"])
print("E1a", i+1)

i = find_contains("integer parityn(8),bandp(mp)")
# insert after the n(mp),ngs(mp) line (i+2)
j = find_eq("x          n(mp),ngs(mp)", i)
insert_after(j, ["      integer kpv(mp),btb(mp),nex1,nex2,ib1,ib2"])
print("E1b", j+1)

i = find_contains("nosub,itt,treverse,complexbins,adia")
lines[i] = lines[i].replace("nosub,itt,treverse,complexbins,adia",
                            "nosub,itt,treverse,complexbins,adia,iftr,iftrv(mp)")
print("E1c", i+1, lines[i].strip())

i = find_contains("elab,quasi,ips,it0,iter")
insert_after(i, ["     x          quasiin,quasiout,"])
print("E1d", i+1)

i = find_contains("kind,lmax,nch,ia,il,ampl,a")
assert "iftr" not in lines[i]
lines[i] = lines[i].rstrip() + ",iftr,kbpot,beef"
print("E1e", i+1, lines[i].strip())

i = find_contains("beta2,beta3,idef,beta2c,beta3c,beta2m,beta3m")
assert "kbpot" not in lines[i]
lines[i] = lines[i].rstrip() + ",kbpot"
print("E1f", i+1)

# ---- E2 defaults ----
i = find_contains("quasi=-1000.")
assert "quasiin" not in lines[i]
lines[i] = lines[i].replace("quasi=-1000.", "quasi=-1000.;")
insert_after(i, ["\t quasiin=-1000.; quasiout=-1000."])
print("E2", i+1)

# ---- E3 bin init ----
i = find_contains("READ IN BIN SPECIFICATIONS")
j = find_eq("ib = 1", i)
insert_after(j, ["\tib1=1; ib2=0  ! AMoro iftr port: entrance / transfer state counts"])
print("E3a", j+1)

i = find_contains("bkind(:)=0; blmax(:)=0")
insert_after(i, ["\t  iftrv(:)=.false.; kpv(:)=0; beefv(:)=0.",
                 "\t  etb(:)=0.; jtb(:)=0.; btb(:)=0"])
print("E3b", i+1)

i = find_contains("ampl(:)=0.; a=0.", j)
lines[i] = lines[i].replace("ampl(:)=0.; a=0.", "ampl(:)=0.; a=0.; iftr=.false.; kbpot=0; beef=0.")
print("E3c", i+1)

# ---- E4 per-bin iftrv / counts ----
i = find_eq("ib = ib+1", j)
assert lines[i+1].strip() == "jp(ib) = spin", lines[i+1]
assert lines[i+2].strip() == "bandp(ib) = parity", lines[i+2]
newblock = [
"\t  iftrv(ib)=iftr",
"\t  kpv(ib)=kbpot",
"\t  beefv(ib)=beef",
"\t  if(.not.iftr) then",
"\t   ib1=ib1+1",
"\t   jp(ib) = spin",
"\t   bandp(ib) = parity",
"\t  else",
"\t   ib2=ib2+1",
"\t   jtb(ib) = spin",
"\t   btb(ib) = parity",
"\t   jp(ib)=0.; bandp(ib)=0  ! copyp=1 states: projectile part copied from state 1 (cf. cdc4fam)",
"\t   ep(ib)=0.",
"\t  endif",
]
lines[i+1:i+3] = newblock
print("E4", i+1)

# ---- E5 quasi split ----
i = find_contains("if(quasi>-100) bhat(ib) = quasi")
lines[i:i+1] = [
"\t  if((quasi>-100).and.(.not.iftrv(ib))) bhat(ib) = quasi",
"\t  if((quasiin>-100).and.(.not.iftrv(ib))) bhat(ib) = quasiin",
"\t  if((quasiout>-100).and.(iftrv(ib))) bhat(ib) = quasiout",
]
print("E5", i+1)

# ---- E6 label 30 nex1/nex2/ep-etb ----
i = find_contains("nex = ib")
assert lines[i+1].strip().startswith("do 32"), lines[i+1]
assert "ep(ib) = begs + bhat(ib)" in lines[i+2], lines[i+2]
newblock = [
"\t  nex1 = ib1",
"\t  nex2 = ib2",
"\t  write(koe,*) ' CDC bins total/incoming/transfer ',",
"     x nex,nex1,nex2",
"\t  do 32 ib=2,nex",
"\t  if(.not.iftrv(ib)) then",
"\t   ep(ib) = begs + bhat(ib)",
"\t  else if(abs(beefv(ib))>0d0) then",
"\t   etb(ib) = bepp(6)+beefv(ib)",
"\t  else",
"\t   etb(ib) = bepp(6)+bhat(ib)",
"\t  endif",
"32\t  continue",
]
# replace lines i+1 .. i+2 (do32 line and ep line) with newblock
lines[i+1:i+3] = newblock
print("E6", i+1)

# ---- E7 partition nexc ----
i = find_contains("nexc=nex")
lines[i] = lines[i].replace("nexc=nex", "nexc=nex1")
print("E7a", i+1)
# transfer nexc=1 : search from partition loop start (nexc line precedes jp(1)=spinn(5))
j = find_contains("do 61 ic=1,icm")
k = find_eq("nexc = 1", j)
lines[k] = lines[k].replace("nexc = 1", "nexc = nex2+1")
print("E7b", k+1)

# ---- E8 state loop ----
i = find_contains("do 60 ia=1,abs(nexc)")
lines[i] = lines[i].replace("do 60 ia=1,abs(nexc)", "do 60 ia=1,nex")
print("E8a", i+1)
# else branch after ia==1 block: find bandt=0; copyt=1 after i
j = find_contains("bandt=0; copyt=1", i)
# preceding line should be 'else'
assert lines[j-1].strip() == "else", lines[j-1]
assert lines[j+1].strip() == "endif", lines[j+1]
newblock = [
"\telse",
"\t  if(ic==1) then",
"\t   if(iftrv(ia)) go to 60",
"\t   bandt=0; copyt=1",
"\t  else if(ic>icp) then",
"\t   if(.not.iftrv(ia)) go to 60",
"\t   jt=jtb(ia); bandt=btb(ia); et=etb(ia); copyt=0",
"\t  else",
"\t   go to 60",
"\t  endif",
"\tendif",
]
lines[j-1:j+2] = newblock
print("E8b", j)

# ---- E9 potential kbpot ----
i = find_contains("READ IN POTENTIAL SPECIFICATIONS")
j = find_contains("l = -1; parity=0", i)
insert_after(j, ["\t kbpot=0"])
print("E9a", j+1)
k = find_contains("if(kp==0) then", i)
insert_before(k, ["\tif(kbpot/=0) kp=kbpot"])
print("E9b", k+1)

# ---- E10 overlaps ----
# locate overlap loop: first 'kbpot = 4'
i = find_contains("kbpot = 4")
insert_after(i, [
"      ini=1; ic2=2",
"      if(iftrv(ia)) then",
"       ini=2",
"       ic2=icp+1",
"       kbpot=6+ini",
"      endif",
])
print("E10a", i+1)
# potbin condition guard
j = find_contains("if(potbin.and.ia>1.and.", i)
lines[j] = lines[j].replace("if(potbin.and.ia>1.and.", "if(potbin.and.ia>1.and..not.iftrv(ia).and.")
print("E10b", j+1, lines[j].strip())
# per-bin kbpot override before isc=bisc(ia) (first after i)
k = find_contains("isc = bisc(ia)", i)
insert_before(k, ["      if(kpv(ia)/=0) kbpot=kpv(ia)"])
print("E10c", k+1)

# ---- E12 kind3 guard + Cfp cycle ----
i = find_contains("icto = 1; icfrom=2; kind=3")
insert_before(i, ["      if(nex1>1) then"])
print("E12a", i+1)
# endif before blocked coupling comment
j = find_contains("Transfer to PP blocked states")
insert_before(j, ["        endif ! nex1>1 (kind3 coupling)"])
print("E12b", j+1)
# Cfp cycle: after kn=knex(ib) in kind3 loop (first after kind3 start)
k = find_contains("kn=knex(ib)", i)
insert_after(k, ["          if(iftrv(ib)) go to 876"])
print("E12c", k+1)

# ---- E13 blocked coupling Cfp cycle ----
i = find_contains("do icto=2,pauli+1")
# Cfp loop is the do ib=1,nex after ia=1; in=1; a=1.0
j = find_contains("do ib=1,nex", i)
insert_after(j, ["\t    if(iftrv(ib)) cycle"])
print("E13", j+1)

# ---- E12d kind3 last-entry sign applies to last entrance bin ----
i = find_contains("do 876 ib=1,nex")
insert_before(i, [
"\t laste=1",
"\t do ib=1,nex",
"\t  if(.not.iftrv(ib)) laste=ib",
"\t enddo",
])
j = find_contains("if(ib==nex) in=-in", i)
lines[j] = lines[j].replace("if(ib==nex) in=-in", "if(ib==laste) in=-in")
print("E12d", i+1, j+1)

# ---- E14 transfer coupling: gs entry (nex1<2) + iftr bins BEFORE Resid entries ----
# (Resid entry keeps in=-2 as the terminating last entry, source convention)
i = find_contains("Transfer to allowed states")
j = find_contains("do in=inmin,2", i)
insert_before(j, [
"\t if(nex1<2) then",
"\t  write(ko1,8739) 1,1,1,knex(1),app(1)",
"\t  write(kos,8740) 1,1,1,knex(1),app(1)",
"\t endif",
"\t ib2=1",
"\t do ib=1,nex",
"\t  if(.not.iftrv(ib)) cycle",
"\t  ib2=ib2+1",
"\t  if(bkind(ib)==3) cycle",
"\t  a=ba(ib)",
"\t  write(ko1,8739) 2,ib2,1,knex(ib),a",
"\t  write(kos,8740) 2,ib2,1,knex(ib),a",
"\t enddo",
])
print("E14", j+1)

# ---- E15 copyp=1 for transfer-bin states in state loop ----
i = find_contains("copyp=0", find_contains("do 60 ia=1,nex"))
insert_after(i, ["\tif(ic>icp.and.ia>1) copyp=1  ! transfer-bin states (iftr port)"])
print("E15", i+1)

# ---- E16 kos state writing: copyp line for transfer bins ----
i = find_contains("if(copyt==0) write(kos,1153)")
assert lines[i+1].strip() == "if(copyt/=0) write(kos,1154) copyt", lines[i+1]
lines[i:i+2] = [
"       if(copyt==0.and.copyp/=0) then",
"        write(kos,1156) jt,  bandt ,et",
"        write(kos,1155) copyp",
"       else if(copyt==0) then",
"        write(kos,1153) jt,  bandt ,et",
"       endif",
"       if(copyt/=0) write(kos,1154) copyt",
]
print("E16", i+1)
# formats 1155/1156 after 1154 format line
j = find_contains("1154 format", i)
insert_after(j, [
" 1155 format('         copyp=',i2,'/')",
" 1156 format('         jt=',f4.1,' ptyt=',i2,' et=',f8.4)",
])
print("E16b", j+1)


# ---- E17 kind4 coupling for transfer bins (postprior=1), as in cdc4fam ----
i = find_contains("write(ko1,1220) 0,pel,exl,lab,lin,lex")
insert_before(i, [
"      if(nex2>0.and.postprior==1) then",
"       icto=icp+1; icfrom=1; kind=4",
"       irem=ncoul; kpcore=reor; betar=3.0; betai=2.0",
"       write(ko1,1220) icto,icfrom,kind,q,irem,kpcore,betar,betai",
"       write(kos,112) icto,icfrom,kind,q,irem,kpcore,betar,betai",
"       write(ko1,8739) 2,1,1,1,1.0d0",
"       write(kos,8739) 2,1,1,1,1.0d0",
"      endif",
])
print("E17", i+1)


# ---- E18 Pauli partition ordering + parity fix for trans<0 (cf. cdc4fam / cdc4k_pauli) ----
# E18a partition numbering
i = find_contains("if(pauli>0) icm=3")
j = find_eq("icp=icp-1", i)
insert_after(j, ["\t\tif(pauli>0) icp=icp-1 ! Pauli partition after transfer (cf. cdc4fam.f)"])
print("E18a", j+1)
# E18b blocked header branch before transfer branch
i = find_eq("else if(ic>icp) then", j)
insert_before(i, [
"\t else if(ic==icm.and.pauli>0.and.trans<0) then",
"\t   namep=namen(2) ; massp=massn(2); zp=chargen(2)",
"   \t   namet=namen(4)(1:6)//'+'//namen(3)(1:1)",
"           masst=massn(4)+massn(3)",
"           zt=chargen(4)+chargen(3)",
"\t   nexc = -1",
"           jp(1)=spinn(2); bandp(1)=parityn(2); ep(1) = 0.",
"           jt=jpp(2)",
"           if(pauli>1) write(koe,*) 'pauli>1+trans<0 unsupported'",
])
print("E18b", i+1)
# E18c qval override
i = find_contains("if(trans<0.and.ic>icp) qval", j)
insert_after(i, ["\t if(ic==icm.and.pauli>0.and.trans<0) qval=0."])
print("E18c", i+1)
# E18d ia==1 pauli state branch
i = find_eq("if(pauli>0.and.ic>1.and.ic<=pauli+1) then")
assert lines[i+1].strip()=="bandt=9*bandt", lines[i+1]
assert lines[i+2].strip()=="et = -bepp(ic)", lines[i+2]
assert lines[i+3].strip()=="endif", lines[i+3]
lines[i:i+4] = [
"\t  if(ic==icm.and.pauli>0.and.trans<0) then",
"\t    bandt=9*parityn(4)",
"\t    if(mod(lpp(2),2)/=0) bandt=-bandt",
"\t    et = -bepp(2)",
"\t   else if(pauli>0.and.trans>=0.and.ic>1.and.ic<=pauli+1) then",
"\t    bandt=9*bandt",
"\t    if(mod(lpp(ic),2)/=0) bandt=-bandt",
"\t    et = -bepp(ic)",
"\t   endif",
]
print("E18d", i+1)
# E18e state-loop else guard for blocked partition
i = find_contains("if(iftrv(ia)) go to 60")
# previous line is if(ic==1) then in the else branch
assert lines[i-1].strip()=="if(ic==1) then", lines[i-1]
insert_before(i-1, [
"\t  if(ic==icm.and.pauli>0.and.trans<0) then",
"\t   go to 60",
"\t  else if(ic==1) then",
])
# remove the original if(ic==1) line now duplicated at i+2 (shifted)
# original if line is now at index i+2 (after 3 inserted lines, original at i-1+3=i+2)
assert lines[i+2].strip()=="if(ic==1) then", lines[i+2]
del lines[i+2]
print("E18e", i+1)
# E18f blocked overlap ic2o
i = find_eq("do ic2=2,pauli+1")
assert lines[i+1].strip()=="kn1=kn1+1", lines[i+1]
insert_after(i+1, ["\tic2o=ic2; if(trans<0.and.pauli>0) ic2o=icm"])
for k in range(i+2, i+10):
    if "write(ko1,852) kn1,ic1,ic2,ini" in lines[k]:
        lines[k]=lines[k].replace("kn1,ic1,ic2,ini","kn1,ic1,ic2o,ini"); print("E18f ko1",k+1)
    if "write(kos,8521) kn1,kn2,ic1,ic2,ini" in lines[k]:
        lines[k]=lines[k].replace("kn1,kn2,ic1,ic2,ini","kn1,kn2,ic1,ic2o,ini"); print("E18f kos",k+1)
# E18g blocked coupling ictoo
i = find_eq("do icto=2,pauli+1")
assert lines[i+1].strip()=="kn = kn+1", lines[i+1]
insert_after(i+1, ["         ictoo=icto; if(trans<0.and.pauli>0) ictoo=icm"])
for k in range(i+2, i+7):
    if "write(ko1,1220) icto,icfrom" in lines[k]:
        lines[k]=lines[k].replace("icto,icfrom","ictoo,icfrom"); print("E18g ko1",k+1)
    if "write(kos,113) icto,icfrom" in lines[k]:
        lines[k]=lines[k].replace("icto,icfrom","ictoo,icfrom"); print("E18g kos",k+1)


# ---- E19 dm=massn(3) in overlap output when transfer bins present (cf. cdc4fam) ----
i = find_contains("er=0; dm=0; e=0")
lines[i] = lines[i].replace("dm=0", "dm=0; if(nex2>0) dm=massn(3)")
print("E19a", i+1, lines[i].strip())
# bin overlap kos writing conditional formats
i = find_contains("write(kos,8525) kbpot,be,isc,ipc,nk,-er")
assert "write(kos,8526)" in lines[i+2], lines[i+2]
lines[i-1:i+4] = [
"\tif(nk/=0.or.abs(er)>eps) then",
"\t if(dm/=0) then",
"\t  write(kos,8527) kbpot,be,isc,ipc,nk,-er,dm",
"\t else",
"\t  write(kos,8525) kbpot,be,isc,ipc,nk,-er",
"\t endif",
"\telse",
"\t if(dm/=0) then",
"\t  write(kos,8528) kbpot,be,isc,ipc,dm",
"\t else",
"\t  write(kos,8526) kbpot,be,isc,ipc",
"\t endif",
"\tendif",
]
print("E19b", i+1)
# formats after 8526 format line
j = find_contains("8526   format", i)
insert_after(j, [
"8527   format('          kbpot=',i2,' be=',f8.4,' isc=',i2,",
"     X   ' ipc=',i1,' nk=',i4,' er=',f8.4,' dm=',f10.6,' /')",
"8528   format('    kbpot=',i2,' be=',f8.4,' isc=',i2,' ipc=',i1,",
"     X   ' dm=',f10.6,' /')",
])
print("E19c", j+1)
# blocked + Resid overlap kos 8526 -> conditional dm format (remaining occurrences after j)
for _ in range(2):
    k = find_contains("write(kos,8526) kbpot,be,isc,ipc", j)
    lines[k:k+1] = [
"\t  if(dm/=0) then",
"\t   write(kos,8528) kbpot,be,isc,ipc,dm",
"\t  else",
"\t   write(kos,8526) kbpot,be,isc,ipc",
"\t  endif",
]
    print("E19d", k+1)
    j = k+5


path.write_text("\n".join(lines)+"\n")
print("patched lines:", len(lines))
