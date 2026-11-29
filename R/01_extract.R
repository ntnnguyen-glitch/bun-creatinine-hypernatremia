# Build one row per patient (index arterial blood gas) from the PhysioNet CSV files.
# Usage: Rscript R/01_extract.R mimic|eicu DATA_ROOT PRIVATE_DIR
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: Rscript R/01_extract.R mimic|eicu DATA_ROOT PRIVATE_DIR")
db <- match.arg(args[1], c("mimic", "eicu"))
root <- normalizePath(args[2], mustWork = TRUE)
private <- args[3]
Sys.umask("077")
dir.create(private, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages({
  library(DBI)
  library(duckdb)
})
con <- dbConnect(duckdb::duckdb(shared_home = FALSE))
on.exit(dbDisconnect(con, shutdown = TRUE), add = TRUE)
invisible(dbExecute(con, "set threads=4"))
invisible(dbExecute(con, "set memory_limit='4GB'"))

quote_sql <- function(x) paste0("'", gsub("'", "''", x, fixed = TRUE), "'")
scan <- function(tab) {
  paste0("read_csv(", quote_sql(file.path(root, paste0(tab, ".csv.gz"))),
         ",header=true,all_varchar=true,quote='\"',escape='\"')")
}
fill <- function(sql, ...) {
  v <- list(...)
  for (n in names(v)) sql <- gsub(paste0("{", n, "}"), v[[n]], sql, fixed = TRUE)
  sql
}
make <- function(name, sql) invisible(dbExecute(con, paste("create temp table", name, "as", sql)))

if (db == "mimic") {
  make("dx", fill(r"---(select hadm_id, bool_or(icd_code in ('N186','Z992','5856','V4511')) esrd,
      bool_or(regexp_matches(icd_code,'^(585|N18)')) ckd,
      bool_or(regexp_matches(icd_code,'^(250|E0[89]|E1[013])')) dm,
      bool_or(regexp_matches(icd_code,'^(428|I50)')) hf from {DX} group by 1)---",
      DX = scan("hosp/diagnoses_icd")))
  make("firststay", fill(r"---(select i.stay_id id,i.subject_id person,i.hadm_id,i.intime::timestamp t,i.outtime::timestamp u,
      h.admittime::timestamp adm,1 site,least(89,p.anchor_age::int+year(h.admittime::timestamp)-p.anchor_year::int) age,
      case p.gender when 'F' then 1 when 'M' then 0 end female,date_diff('second',t,u)/60.0 icuend,
      date_diff('second',t,adm)/60.0 hospstart,coalesce(dx.esrd,false) esrd,coalesce(ckd,false)::int ckd,
      coalesce(dm,false)::int dm,coalesce(hf,false)::int hf
      from {ICU} i join {PAT} p using(subject_id)
      join {ADM} h on i.hadm_id=h.hadm_id left join dx on dx.hadm_id=i.hadm_id
      qualify row_number() over(partition by i.subject_id order by i.intime,i.stay_id)=1)---",
      ICU = scan("icu/icustays"), PAT = scan("hosp/patients"), ADM = scan("hosp/admissions")))
} else {
  make("dx", fill(r"---(with v as (select patientunitstayid,upper(coalesce(icd9code,'')) code,lower(coalesce(diagnosisstring,'')) descr
      from {DX}) select patientunitstayid,
      bool_or(regexp_matches(code,'(^|, *)(585[.]6|N18[.]6|V45[.]11|Z99[.]2)(,|$)') or
      regexp_matches(descr,'end.stage renal disease|chronic renal failure[|]dialysis dependent')) esrd,
      bool_or(regexp_matches(code,'(^|, *)(585|N18)') or regexp_matches(descr,'chronic kidney disease|chronic renal failure')) ckd,
      bool_or(regexp_matches(code,'(^|, *)(250|E0[89]|E1[013])') or descr like '%diabetes mellitus%') dm,
      bool_or(regexp_matches(code,'(^|, *)(428|I50)') or descr like '%congestive heart failure%') hf from v group by 1)---",
      DX = scan("diagnosis")))
  make("firststay", fill(r"---(select p.patientunitstayid id,uniquepid person,hospitalid::int site,
      unitdischargeoffset::int icuend,hospitaladmitoffset::int hospstart,
      case when trim(age)='> 89' then 89 else try_cast(age as int) end age,
      case gender when 'Male' then 0 when 'Female' then 1 end female, coalesce(dx.esrd,false) esrd,
      coalesce(ckd,false)::int ckd, coalesce(dm,false)::int dm,coalesce(hf,false)::int hf
      from {PAT} p left join dx using(patientunitstayid) where unitvisitnumber::int=1 and uniquepid is not null
      qualify row_number() over(partition by uniquepid order by hospitaldischargeyear::int,patienthealthsystemstayid::int,p.patientunitstayid::int)=1)---",
      PAT = scan("patient")))
}
make("base", "select * from firststay where age>=18 and female is not null and icuend>0 and not esrd")

if (db == "mimic") {
  mapping <- list(art = "52033", ph = "50820", co2 = "50818", po2 = "50821", fio = "50816",
                  cr = c("50912", "52546"), na = c("50983", "52623"), bun = c("51006", "52647"),
                  glu = c("50931", "52569"), lac = c("50813", "52442", "53154"))
  codes <- paste(quote_sql(unlist(mapping, use.names = FALSE)), collapse = ",")
  labels <- paste0("case ", paste(vapply(names(mapping), function(n)
    paste0("when l.itemid in (", paste(quote_sql(mapping[[n]]), collapse = ","), ") then '", n, "'"),
    character(1)), collapse = " "), " end")
  make("lab", fill(r"---(select b.id,specimen_id sample,date_diff('second',b.t,l.charttime::timestamp)/60.0 m,
      {LABELS} k,try_cast(valuenum as double) v,lower(trim(valueuom)) unit,lower(trim(valueuom)) interface,
      case when itemid='52033' then upper(trim(value)) end spec from {LAB} l join base b
      on l.subject_id=b.person and (l.hadm_id=b.hadm_id or l.hadm_id is null)
      and l.charttime::timestamp between greatest(b.adm,b.t-interval '6 hour') and least(b.u,b.t+interval '96 hour')
      where itemid in ({CODES}))---", LABELS = labels, LAB = scan("hosp/labevents"), CODES = codes))
} else {
  mapping <- c(ph = "pH", co2 = "paCO2", po2 = "paO2", fio = "FiO2", cr = "creatinine",
               na = "sodium", bun = "BUN", glu = "glucose", lac = "lactate")
  labels <- paste0("case labname ", paste0("when ", quote_sql(mapping), " then '", names(mapping), "'", collapse = " "), " end")
  make("lab", fill(r"---(select b.id,labresultoffset sample,labresultoffset::int m,{LABELS} k,try_cast(labresult as double) v,
      lower(trim(labmeasurenamesystem)) unit,lower(trim(labmeasurenameinterface)) interface,null::varchar spec
      from {LAB} l join base b on l.patientunitstayid=b.id where labname in ({NAMES})
      and labresultoffset::int between greatest(-360,hospstart) and least(icuend,5760)
      qualify row_number() over(partition by b.id,labname,labresultoffset order by try_cast(labresultrevisedoffset as int) desc nulls last,labid::bigint desc)=1)---",
      LABELS = labels, LAB = scan("lab"), NAMES = paste(quote_sql(mapping), collapse = ",")))
}

# Plausible ranges and units for each analyte.
make("clean", r"---(select * exclude(v),case
  when k='ph' and v between 6.7 and 7.8 then v
  when k='co2' and unit='mm hg' and v between 10 and 180 then v
  when k='po2' and unit='mm hg' and v between 20 and 650 then v
  when k='fio' and (unit in ('%','percent') or unit is null) and v between 21 and 100 then v/100
  when k='cr' and unit='mg/dl' and interface=unit and v between 0.1 and 30 then v
  when k='bun' and unit='mg/dl' and interface=unit and v between 1 and 300 then v
  when k='na' and unit in ('meq/l','mmol/l') and v between 100 and 185 then v
  when k='glu' and unit='mg/dl' and v between 20 and 1500 then v
  when k='lac' and unit='mmol/l' and v between 0.1 and 32 then v end val from lab)---")

gasfields <- paste0("max(val) filter(where k='", c("ph", "co2", "po2", "fio"), "') ", c("ph", "co2", "po2", "fio"), collapse = ",")
marker <- if (db == "mimic") "and bool_or(k='art' and spec in ('ART','ART.','ARTERIAL'))" else ""
make("idx", fill(r"---(select id,sample,m,{GAS} from clean where m>=0 and m<1440 group by id,sample,m
 having ph is not null and co2 is not null and po2 is not null {MARKER}
 qualify row_number() over(partition by id order by m,sample)=1)---", GAS = gasfields, MARKER = marker))
make("chem", "select id,m,k,median(val) val from clean where val is not null and k in ('na','cr','bun','glu','lac') group by all")
kv <- c("na", "cr", "bun", "glu", "lac")
fields <- paste0("arg_max(val,z.m) filter(where k='", kv, "') ", kv, ", max(z.m) filter(where k='", kv, "') ", kv, "_m", collapse = ",")
make("early", fill("select i.id,{FIELDS} from idx i join chem z on z.id=i.id and z.m between i.m-360 and i.m group by i.id", FIELDS = fields))
# Alternative pairing: the most recent time point at which both BUN and creatinine were reported.
make("pair", r"---(select id, arg_max(bun, pm) bun2, arg_max(cr, pm) cr2, max(pm) pair_m from (
  select i.id, z.m pm, max(z.val) filter(where z.k='bun') bun, max(z.val) filter(where z.k='cr') cr
  from idx i join chem z on z.id=i.id and z.m between i.m-360 and i.m and z.k in ('bun','cr') group by i.id, z.m
  having bun is not null and cr is not null) group by id)---")
make("sodium", "select i.id,z.m-i.m delay,val from idx i join chem z on z.id=i.id and z.k='na' and z.m>=i.m and z.m-i.m<=4320")
make("follow", r"---(select id,max(val) filter(where delay<=360) earlymax,max(val) filter(where delay>360) peak,
  count(*) filter(where delay>360) ntests,min(delay) filter(where delay>360 and val>145) firsthigh,
  first(val order by abs(delay-1440),delay) filter(where delay>1080 and delay<=1800) at24 from sodium group by id)---")
make("target", r"---(select i.id,i.m,b.* exclude(id),i.ph,i.co2,i.po2,i.fio,e.* exclude(id),
 f.earlymax,f.peak,coalesce(ntests,0) ntests,f.firsthigh,f.at24,p.bun2,p.cr2,p.pair_m
 from idx i join base b using(id) left join early e using(id) left join follow f using(id) left join pair p using(id))---")

# Medication orders started in the 24 h before the index gas; charted fluids from ICU admission to the gas.
if (db == "mimic") {
  make("orders", fill(r"---(select g.id,lower(d.drug) drug,upper(coalesce(d.route,'')) route
     from target g join {RX} d using(hadm_id)
     where d.starttime::timestamp between greatest(g.adm,g.t + (g.m-1440)*interval '1 minute') and g.t+g.m*interval '1 minute')---",
     RX = scan("hosp/prescriptions")))
  # Inputs charted from ICU admission to the gas; an infusion still running at the gas is counted
  # in proportion to the time elapsed before the gas.
  make("fluids", fill(r"---(select g.id, x.itemid='225158' saline, x.itemid='225161' hyper,
      try_cast(x.amount as double) * least(1.0, date_diff('second', x.starttime::timestamp, g.t + g.m*interval '1 minute') /
        greatest(1.0, date_diff('second', x.starttime::timestamp, x.endtime::timestamp))) ml
    from target g join {INP} x on x.stay_id=g.id
    where x.amountuom='mL' and lower(coalesce(x.statusdescription,'')) not like '%rewrit%'
    and x.starttime::timestamp>=g.t and x.starttime::timestamp<g.t+g.m*interval '1 minute'
    and x.endtime::timestamp>=x.starttime::timestamp and try_cast(x.amount as double)>0)---", INP = scan("icu/inputevents")))
} else {
  make("orders", fill(r"---(select g.id,lower(d.drugname) drug,upper(coalesce(routeadmin,'')) route
    from target g join {MED} d on g.id=d.patientunitstayid
    where try_cast(drugstartoffset as int) between greatest(g.hospstart,g.m-1440) and g.m
    and try_cast(drugorderoffset as int)<=g.m and lower(coalesce(drugordercancelled,'')) not in ('yes','true','1')
    and coalesce(lower(prn),'') not in ('yes','true','1'))---", MED = scan("medication")))
  make("fluids", fill(r"---(select g.id,try_cast(x.cellvaluenumeric as double) ml,
    regexp_matches(lower(trim(x.celllabel)),'^volume [(]ml[)]-sodium chloride ([(]normal saline[)] )?0[.]9 ?% (infusion|bolus)( |$)')
     and not regexp_matches(lower(x.celllabel),'with|flush|potassium|premix') saline,
    regexp_matches(lower(x.celllabel),'sodium chloride 3 ?%|hypertonic saline') hyper
    from target g join {IO} x on x.patientunitstayid=g.id
    where try_cast(x.intakeoutputoffset as int) between 0 and g.m
    and lower(x.cellpath) like '%intake%' and lower(x.cellpath) not like '%output|output%'
    and regexp_matches(lower(x.celllabel),'volume.*[(]ml[)]') and try_cast(x.cellvaluenumeric as double)>0)---",
    IO = scan("intakeOutput")))
}
make("medflags", r"---(select id,1 anyorder,
 max(regexp_matches(drug,'furosemide|lasix|bumetanide|bumex|torsemide|demadex')::int) loopord,
 max((regexp_matches(drug,'hydrocortisone|predniso|methylpred|dexamethasone|solu-medrol|solu-cortef|decadron') and
 regexp_matches(lower(route),'^(iv|po|im$|oral|intraven|by mouth|ng|og|gt|gast|enteral|intra.muscular|per tube)'))::int) steroid,
 max(regexp_matches(drug,'sodium bicarb|nahco3')::int) bicarb from orders where nullif(trim(drug),'') is not null group by id)---")
make("fluidflags", "select id,1 fluidrecord,sum(ml) filter(where saline) salineml,max(hyper::int) hypertonic from fluids where ml<=10000 group by id")

# Illness severity and invasive ventilation on ICU day 1 (used in a sensitivity analysis only).
# MIMIC-IV: SOFA score from the first 24 h of the ICU stay. eICU-CRD: APACHE IV acute physiology score.
if (db == "mimic") {
  make("sl", fill(r"---(select g.id, l.itemid, l.specimen_id sp, date_diff('second', g.t, l.charttime::timestamp)/60.0 tz,
      try_cast(l.valuenum as double) v, upper(trim(l.value)) val
      from {LAB} l join target g on l.hadm_id=g.hadm_id
      where l.itemid in ('51265','50885','50912','50821','50816','52033')
      and l.charttime::timestamp between g.t and g.t + interval '24 hour')---", LAB = scan("hosp/labevents")))
  make("ch", fill(r"---(select g.id, c.itemid, date_diff('second', g.t, c.charttime::timestamp)/60.0 tz,
      try_cast(c.valuenum as double) v, lower(trim(c.value)) val
      from {CH} c join target g on c.stay_id=g.id
      where c.itemid in ('226732','223835','220052','220181','225312','220739','223900','223901')
      and coalesce(c.warning,'0')<>'1' and c.charttime::timestamp between g.t - interval '4 hour' and g.t + interval '24 hour')---",
      CH = scan("icu/chartevents")))
  q <- function(sql) dbGetQuery(con, sql)
  ids <- q("select id, date_diff('second', t, u)/3600.0 icu_hours from target")
  labd <- q("select id, min(v) filter(where itemid='51265' and v between 1 and 2000) plt,
      max(v) filter(where itemid='50885' and v between 0.1 and 70) bili,
      max(v) filter(where itemid='50912' and v between 0.1 and 30) crmax from sl group by id")
  pf <- q("with po as (select l.id, l.sp, l.tz, l.v po from sl l where l.itemid='50821' and l.v between 20 and 700
             and exists (select 1 from sl s where s.itemid='52033' and s.sp=l.sp and s.id=l.id and s.val in ('ART','ART.','ARTERIAL'))),
           fl as (select id, sp, case when v between 21 and 100 then v/100 end fio from sl where itemid='50816'),
           fc as (select id, tz, case when v between 21 and 100 then v/100 when v between 0.21 and 1 then v end fio from ch where itemid='223835'),
           j as (select po.id, po.po, coalesce(fl.fio, (select arg_max(fc.fio, fc.tz) from fc where fc.id=po.id and fc.tz between po.tz-240 and po.tz)) fio
                 from po left join fl on fl.id=po.id and fl.sp=po.sp)
      select id, min(po/fio) pf from j where fio is not null group by id")
  mapd <- q("select id, min(v) mapmin from ch where itemid in ('220052','220181','225312') and v between 20 and 200 and tz between 0 and 1440 group by id")
  gcs <- q("with x as (select id, tz, max(v) filter(where itemid='220739') e,
             max(case when itemid='223900' and val='no response-ett' then 0 when itemid='223900' then v end) vb,
             max(v) filter(where itemid='223901') mo from ch where itemid in ('220739','223900','223901') and tz between 0 and 1440 group by id, tz)
      select id, min(case when vb=0 then 15 else e+vb+mo end) gcs from x where e is not null and vb is not null and mo is not null group by id")
  ett <- q("select distinct id, 1 ett from ch where itemid='226732' and val in ('endotracheal tube','tracheostomy tube') and tz between 0 and 1440")
  vent <- q(fill(r"---(select distinct g.id, 1 ventproc from {PR} p join target g on p.stay_id=g.id
      where p.itemid='225792' and p.starttime::timestamp < g.t + interval '24 hour' and p.endtime::timestamp > g.t)---", PR = scan("icu/procedureevents")))
  vp <- q(fill(r"---(select g.id,
      max(r) filter(where e.itemid='221906') norepi, max(r) filter(where e.itemid='221289') epi,
      max(r) filter(where e.itemid='221662') dopa, max(r) filter(where e.itemid='221653') dobu
      from (select stay_id, itemid, starttime, endtime,
              case when rateuom='mcg/kg/min' then try_cast(rate as double)
                   when rateuom='mcg/min' and try_cast(patientweight as double)>0 then try_cast(rate as double)/try_cast(patientweight as double) end r
            from {INP} where itemid in ('221906','221289','221662','221653')) e
      join target g on e.stay_id=g.id
      where e.starttime::timestamp < g.t + interval '24 hour' and e.endtime::timestamp > g.t group by g.id)---", INP = scan("icu/inputevents")))
  uo <- q(fill(r"---(select g.id, sum(case when o.itemid='227488' then -try_cast(o.value as double) else try_cast(o.value as double) end) uo
      from {OUT} o join target g on o.stay_id=g.id
      where o.itemid in ('226559','226560','226561','226584','226563','226564','226565','226567','226557','226558','227488','227489')
      and o.charttime::timestamp between g.t and g.t + interval '24 hour' group by g.id)---", OUT = scan("icu/outputevents")))
  w <- Reduce(function(a, b) merge(a, b, by = "id", all.x = TRUE), list(ids, labd, pf, mapd, gcs, ett, vent, vp, uo))
  z0 <- function(x) ifelse(is.na(x), 0, x)
  w$imv <- as.integer(!is.na(w$ett) | !is.na(w$ventproc))
  resp <- with(w, ifelse(is.na(pf), 0, ifelse(pf < 100 & imv == 1, 4, ifelse(pf < 200 & imv == 1, 3, ifelse(pf < 300, 2, ifelse(pf < 400, 1, 0))))))
  coag <- with(w, ifelse(is.na(plt), 0, ifelse(plt < 20, 4, ifelse(plt < 50, 3, ifelse(plt < 100, 2, ifelse(plt < 150, 1, 0))))))
  liver <- with(w, ifelse(is.na(bili), 0, ifelse(bili >= 12, 4, ifelse(bili >= 6, 3, ifelse(bili >= 2, 2, ifelse(bili >= 1.2, 1, 0))))))
  cardio <- with(w, ifelse(z0(dopa) > 15 | z0(epi) > 0.1 | z0(norepi) > 0.1, 4, ifelse(z0(dopa) > 5 | z0(epi) > 0 | z0(norepi) > 0, 3,
                    ifelse(z0(dopa) > 0 | z0(dobu) > 0, 2, ifelse(!is.na(mapmin) & mapmin < 70, 1, 0)))))
  cns <- with(w, ifelse(is.na(gcs), 0, ifelse(gcs < 6, 4, ifelse(gcs < 10, 3, ifelse(gcs < 13, 2, ifelse(gcs < 15, 1, 0))))))
  ren_cr <- with(w, ifelse(is.na(crmax), 0, ifelse(crmax >= 5, 4, ifelse(crmax >= 3.5, 3, ifelse(crmax >= 2, 2, ifelse(crmax >= 1.2, 1, 0))))))
  ren_uo <- with(w, ifelse(is.na(uo) | icu_hours < 24, 0, ifelse(uo < 200, 4, ifelse(uo < 500, 3, 0))))
  w$sev <- resp + coag + liver + cardio + cns + pmax(ren_cr, ren_uo)
  dbWriteTable(con, "sev", w[, c("id", "sev", "imv")], temporary = TRUE, overwrite = TRUE)
} else {
  make("sev", fill(r"---(select g.id, s.sev, v.imv from target g
      left join (select try_cast(patientunitstayid as int) id, max(try_cast(acutephysiologyscore as int)) sev from {APR}
                 where apacheversion='IV' and try_cast(acutephysiologyscore as int)>=0 group by 1) s on s.id=g.id
      left join (select try_cast(patientunitstayid as int) id, max(try_cast(ventday1 as int)) imv from {APV} group by 1) v on v.id=g.id)---",
      APR = scan("apachePatientResult"), APV = scan("apachePredVar")))
}

drop <- if (db == "mimic") "person,hadm_id,t,u,adm" else "person"
out_file <- file.path(private, paste0(db, ".csv"))
invisible(dbExecute(con, paste0("copy (select g.* exclude(", drop, "),o.* exclude(id),v.* exclude(id),s.* exclude(id)
 from target g left join medflags o using(id) left join fluidflags v using(id) left join sev s using(id)) to ",
 quote_sql(out_file), " (header,format csv)")))
counts <- dbGetQuery(con, "select (select count(*) from firststay) index_stays,
 (select count(*) from firststay where age>=18 and female is not null and icuend>0) adults_valid,
 (select count(*) from base) no_esrd,(select count(*) from idx) firstgas")
write.csv(counts, file.path(private, paste0(db, "_counts.csv")), row.names = FALSE)
cat(db, "patients with an index gas:", counts$firstgas, "\n")
