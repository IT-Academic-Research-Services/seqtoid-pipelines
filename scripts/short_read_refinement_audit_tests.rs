// Included only inside the existing #[cfg(test)] module. No production changes.
fn refinement_audit_file_stream(path: PathBuf) -> (ReceiverStream<ParseOutput>, JoinHandle<Result<()>>) {
    let (tx,rx)=mpsc::channel(64);
    let task=tokio::spawn(async move {
        let mut lines=TokioBufReader::new(TokioFile::open(path).await?).lines();
        while let Some(line)=lines.next_line().await? {
            tx.send(ParseOutput::Bytes(Bytes::from(format!("{}\n",line)))).await
                .map_err(|_|anyhow!("Audit file receiver closed"))?;
        }
        Ok(())
    });
    (ReceiverStream::new(rx),task)
}
fn refinement_audit_sink(path: PathBuf) -> (Sender<ParseOutput>, JoinHandle<Result<()>>) {
    let (tx,mut rx)=mpsc::channel(64);
    let task=tokio::spawn(async move {
        let mut file=TokioFile::create(path).await?;
        while let Some(item)=rx.recv().await {
            let ParseOutput::Bytes(bytes)=item else {return Err(anyhow!("Audit sink expected bytes"));};
            file.write_all(&bytes).await?;
        }
        file.flush().await?;Ok(())
    });
    (tx,task)
}

#[tokio::test]
#[ignore = "saved refinement audit: requires REFINE_BASE, REFINE_MAPPING, REFINE_OUTPUT, REFINE_DB"]
async fn integration_saved_contig_refinement_replay() -> Result<()> {
    let base=PathBuf::from(std::env::var("REFINE_BASE")?);
    let mapping_path=PathBuf::from(std::env::var("REFINE_MAPPING")?);
    let output=PathBuf::from(std::env::var("REFINE_OUTPUT")?);
    let db=std::env::var("REFINE_DB")?;
    refinement_audit_run(base,mapping_path,output,db).await
}

async fn refinement_audit_run(base:PathBuf,mapping_path:PathBuf,output:PathBuf,db:String) -> Result<()> {
    anyhow::ensure!(db=="nt" || db=="nr","REFINE_DB must be nt or nr");
    // A fresh directory prevents stale files from looking like successful output.
    std::fs::create_dir(&output)?;
    let prefix=if db=="nt" {"gsnap"} else {"rapsearch2"};
    let mode=if db=="nt" {"full_nt"} else {"nr_addition_only"};
    let mut config=(*create_test_run_config()).clone();
    config.out_dir=output.clone();config.base_buffer_size=64;
    let config=Arc::new(config);
    let mapping:serde_json::Value=serde_json::from_reader(std::io::BufReader::new(std::fs::File::open(&mapping_path)?))?;
    let read2contig:HashMap<String,String>=serde_json::from_value(mapping["read2contig"].clone())?;
    anyhow::ensure!(read2contig.keys().all(|k|k.ends_with("/1") || k.ends_with("/2")),"Mapping lacks mate provenance");
    let read2contig=Arc::new(read2contig);
    drop(mapping);
    let clusters=Arc::new(DashMap::new());
    let mut lines=TokioBufReader::new(TokioFile::open(base.join("duplicate_cluster_sizes.tsv")).await?).lines();
    anyhow::ensure!(lines.next_line().await?.as_deref()==Some("representative read id\tcluster size"),"Unexpected cluster header");
    while let Some(line)=lines.next_line().await? {
        let fields:Vec<_>=line.split('\t').collect();
        anyhow::ensure!(fields.len()==2 && !fields[0].is_empty(),"Malformed cluster row");
        let size:u64=fields[1].parse()?;anyhow::ensure!(size>0,"Zero cluster size");
        anyhow::ensure!(clusters.insert(fields[0].into(),ClusterInfo{size,members:Vec::new()}).is_none(),"Duplicate cluster ID");
    }
    // Feed the saved locked M8/summary pairs through the real summary builder.
    // NR summary IDs are used ONLY to build accession taxonomy; its read dict
    // is discarded because legacy unsuffixed calls have no recoverable mate.
    let m8_path=base.join(format!("{}.deduped.m8",prefix));
    let summary_path=base.join(format!("{}.hitsummary.tab",prefix));
    let mut lineage=AHashMap::new();
    let mut summary=TokioBufReader::new(TokioFile::open(&summary_path).await?).lines();
    while let Some(line)=summary.next_line().await? {
        let f:Vec<_>=line.split('\t').collect();anyhow::ensure!(f.len()==7,"Expected initial seven-column summary");
        let taxid:i32=f[2].parse()?;
        let lin=[f[4].parse::<i32>()?,f[5].parse::<i32>()?,f[6].parse::<i32>()?];
        if let Some(previous)=lineage.insert(taxid,lin) {anyhow::ensure!(previous==lin,"Conflicting lineage for {}",taxid);}
        if db=="nt" {anyhow::ensure!(f[0].ends_with("/1") || f[0].ends_with("/2"),"NT initial hit lacks mate provenance");}
    }
    let (pair_tx,pair_rx)=mpsc::channel(64);
    let producer=tokio::spawn(async move {
        let mut m8=TokioBufReader::new(TokioFile::open(m8_path).await?).lines();
        let mut hits=TokioBufReader::new(TokioFile::open(summary_path).await?).lines();
        loop {
            match (m8.next_line().await?,hits.next_line().await?) {
                (None,None)=>break,
                (Some(m),Some(h))=>{
                    anyhow::ensure!(m.split('\t').next()==h.split('\t').next(),"Initial M8/summary IDs differ");
                    pair_tx.send(ReducedRead{seq:0,accession:String::new(),dedup:format!("{}\n",m).into_bytes(),summary:format!("{}\n",h).into_bytes()}).await
                        .map_err(|_|anyhow!("Summary receiver closed"))?;
                }
                _=>return Err(anyhow!("Initial M8/summary lengths differ")),
            }
        }
        Ok::<(),anyhow::Error>(())
    });
    let (mut reads,accessions,_,_)=summarize_hits(config.clone(),ReceiverStream::new(pair_rx),clusters.clone(),1).await?;
    producer.await??;
    if db=="nr" {reads.clear();}
    // Accession species lineages are also needed for newly added reads.
    for hit in accessions.values() {
        let lin=[hit.taxid,hit.genus_taxid,hit.family_taxid];
        if let Some(previous)=lineage.insert(hit.taxid,lin) {anyhow::ensure!(previous==lin,"Conflicting accession lineage");}
    }
    let lineage=Arc::new(lineage);
    let dict=Arc::new(Mutex::new(reads));
    let keep=Arc::new(|_:&[i32]|true); // Explicit no-filter boundary audit.
    let (top,top_task)=refinement_audit_file_stream(base.join("assembly").join(format!("{}.blast.top.m8",prefix)));
    let (lin_tx,lin_task)=refinement_audit_sink(output.join("contig_lineage.tsv"));
    let (blast_tx,blast_task)=refinement_audit_sink(output.join("read_blast.m8"));
    let (updated_tx,updated_task)=refinement_audit_sink(output.join("updated.tsv"));
    let (added_tx,added_task)=refinement_audit_sink(output.join("added.tsv"));
    update_read_dict(config.clone(),read2contig,top,dict.clone(),lineage.clone(),Arc::new(accessions),keep.clone(),&db,
        lin_tx,blast_tx,updated_tx,added_tx).await?;
    top_task.await??;for task in [lin_task,blast_task,updated_task,added_task] {task.await??;}
    drop(dict);
    let empty=output.join("empty.tsv");tokio::fs::write(&empty,b"").await?;
    let (updated,ut)=refinement_audit_file_stream(output.join("updated.tsv"));
    let (added,at)=refinement_audit_file_stream(output.join("added.tsv"));
    let (blast,bt)=refinement_audit_file_stream(output.join("read_blast.m8"));
    let (hits,ht)=refinement_audit_file_stream(if db=="nt" {base.join(format!("{}.hitsummary.tab",prefix))} else {empty.clone()});
    let (m8,mt)=refinement_audit_file_stream(if db=="nt" {base.join(format!("{}.deduped.m8",prefix))} else {empty});
    let (m8_tx,m8_task)=refinement_audit_sink(output.join("refined.m8"));
    let (hit_tx,hit_task)=refinement_audit_sink(output.join("refined.hitsummary.tab"));
    generate_m8_and_hit_summary(config,updated,added,blast,hits,m8,m8_tx,hit_tx).await?;
    for task in [ut,at,bt,ht,mt,m8_task,hit_task] {task.await??;}
    let (m8,mt)=refinement_audit_file_stream(output.join("refined.m8"));
    let (hits,ht)=refinement_audit_file_stream(output.join("refined.hitsummary.tab"));
    let (tx,mut rx)=mpsc::unbounded_channel();
    let count_path=output.join("counts.jsonl");
    let writer=tokio::spawn(async move {
        let mut file=TokioFile::create(count_path).await?;
        while let Some(item)=rx.recv().await {let ParseOutput::Bytes(bytes)=item else {return Err(anyhow!("Expected count bytes"));};file.write_all(&bytes).await?;}
        file.flush().await?;Ok::<(),anyhow::Error>(())
    });
    crate::utils::blast::generate_short_read_refined_taxon_counts(m8,hits,&db,lineage,keep,clusters,tx,1,1024).await?;
    mt.await??;ht.await??;writer.await??;
    tokio::fs::write(output.join("COMPLETE.json"),serde_json::to_vec_pretty(&serde_json::json!({
        "mode":mode,"filters":"none","mapping":mapping_path,"base":base,
        "scope":"NT full rewrite; NR addition-only; no BLAST top selection or merged NT/NR precedence"}))?).await?;
    Ok(())
}

#[tokio::test]
async fn integration_contig_reassignment_rewrite_and_counts() -> Result<()> {
    let dir=tempfile::tempdir()?;
    let base=dir.path().join("sample");tokio::fs::create_dir_all(base.join("assembly")).await?;
    tokio::fs::write(base.join("duplicate_cluster_sizes.tsv"),
        "representative read id\tcluster size\nx\t7\ny\t3\nz\t2\n").await?;
    let row=|id:&str,acc:&str|format!("{}\t{}\t99\t30\t0\t0\t1\t30\t1\t30\t1e-9\t50\n",id,acc);
    tokio::fs::write(base.join("gsnap.deduped.m8"),format!("{}{}{}",row("x/1","A"),row("y/1","B"),row("z/1","A"))).await?;
    tokio::fs::write(base.join("gsnap.hitsummary.tab"),
        "x/1\t1\t11\tA\t11\t111\t1111\ny/1\t1\t22\tB\t22\t222\t2222\nz/1\t1\t11\tA\t11\t111\t1111\n").await?;
    tokio::fs::write(base.join("assembly/gsnap.blast.top.m8"),
        "C\tB\t98\t60\t1\t0\t1\t60\t1\t60\t1e-20\t100\t100\t1000\n").await?;
    let mapping=dir.path().join("mapping.json");
    tokio::fs::write(&mapping,br#"{"read2contig":{"x/1":"C","x/2":"C"}}"#).await?;
    let out=dir.path().join("out");
    refinement_audit_run(base,mapping,out.clone(),"nt".into()).await?;
    let updated=tokio::fs::read_to_string(out.join("updated.tsv")).await?;
    let added=tokio::fs::read_to_string(out.join("added.tsv")).await?;
    assert_eq!(updated.lines().count(),1);assert!(updated.starts_with("x/1\t1\t22\tA\t"));
    assert_eq!(added.lines().count(),1);assert!(added.starts_with("x/2\t1\t22\tB\t"));
    let hits=tokio::fs::read_to_string(out.join("refined.hitsummary.tab")).await?;
    assert_eq!(hits.lines().count(),4);
    let m8=tokio::fs::read_to_string(out.join("refined.m8")).await?;
    assert!(m8.lines().any(|l|l.starts_with("x/1\tB\t")));
    assert!(m8.lines().any(|l|l.starts_with("x/2\tB\t")));
    let mut counts=HashMap::new();
    for line in tokio::fs::read_to_string(out.join("counts.jsonl")).await?.lines() {
        let v:serde_json::Value=serde_json::from_str(line)?;
        if v["tax_level"]==1 {counts.insert(v["tax_id"].as_i64().unwrap(),v);}
    }
    assert_eq!(counts[&22]["unique_count"],3);assert_eq!(counts[&22]["nonunique_count"],17);
    assert_eq!(counts[&11]["unique_count"],1);assert_eq!(counts[&11]["nonunique_count"],2);
    Ok(())
}
