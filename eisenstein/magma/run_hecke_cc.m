/*
  Regenerate only the Eisenstein mf_hecke_cc table, split by level (N mod Jobs).
  Run from eisenstein/magma/:  magma B:=4000 Jobs:=32 JobId:=i [folder:="../data/"] run_hecke_cc.m
  (Jobs:=1 JobId:=0 for a single process).  Compile the package once first, in a
  single process, or parallel workers race to rewrite the .sig files.
  Writes <folder>Nk2_mf_hecke_cc_<B>.m.txt, with _<JobId> appended when Jobs > 1;
  job 0 carries the header, so concatenating the slices in JobId order gives the table.
*/
AttachSpec("../../magma/mf.spec");
load "data_to_tables.m";
if Type(B) eq MonStgElt then B := StringToInteger(B); end if;
if Type(Jobs) eq MonStgElt then Jobs := StringToInteger(Jobs); end if;
if Type(JobId) eq MonStgElt then JobId := StringToInteger(JobId); end if;
if not assigned folder then folder := "../data/"; end if;
suffix := Sprintf("%o.m.txt", B);
FormatHeckeCCData(folder cat "Nk2_" cat suffix, folder cat "Nk2_mf_hecke_cc_" cat suffix
                  : Eisenstein, conrey_labels := folder cat "Nk2_conrey_" cat suffix,
                    Jobs := Jobs, JobId := JobId);
exit;
