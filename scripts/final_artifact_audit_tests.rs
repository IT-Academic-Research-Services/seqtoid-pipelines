// Synthetic artifact boundary audit. No production implementation is copied.
#[tokio::test]
async fn integration_taxid_fasta_sorted_locators() -> Result<()> {
    use crate::utils::fastx::{generate_initial_taxid_fasta, generate_taxid_locator,
        InitialAnnotatedRecord, SequenceRecord};
    use std::collections::BTreeMap;
    // Positive, distinct taxonomy for opposite mates. Shared NT genus/family
    // exercises multi-record ranges. Different lengths expose offset mistakes.
    let fixtures = [
        ("p/1","ACGT", [11,101,1001], [21,201,2001]),
        ("p/2","TTGCA", [12,101,1001], [22,202,2002]),
        ("q/2","GG", [11,101,1001], [23,203,2003]),
    ];
    let fasta = |id:String,seq:&str| SequenceRecord::Fasta {
        id,desc:None,seq:Bytes::copy_from_slice(seq.as_bytes())
    };
    for reverse in [false,true] {
        let config=create_test_run_config();
        let artifact_dir=tempfile::tempdir()?;
        let mut artifact_tasks=Vec::new();
        let mut artifact_done=Vec::new();
        let mut raw_expected=Vec::new();
        let (tx,rx)=mpsc::channel(8);
        let mut expected=BTreeMap::new();
        let mut nt=AHashMap::new();let mut nr=AHashMap::new();let mut lineage=AHashMap::new();
        let mut items=fixtures.to_vec();if reverse {items.reverse();}
        for (id,seq,n,t) in items {
            nt.insert(id.to_string(),(n[0],1));nr.insert(id.to_string(),(t[0],1));
            lineage.insert(n[0],n);lineage.insert(t[0],t);
            let annotated=format!("NR:R{}:NT:N{}:{}",t[0],n[0],id);
            let header=format!("family_nr:{}:family_nt:{}:genus_nr:{}:genus_nt:{}:species_nr:{}:species_nt:{}:{}",
                t[2],n[2],t[1],n[1],t[0],n[0],annotated);
            expected.insert(header,seq.to_string());
            raw_expected.extend_from_slice(format!(">{}\n{}\n",annotated,seq).as_bytes());
            tx.send(InitialAnnotatedRecord{record:fasta(annotated,seq),
                nt_read_id:id.into(),nr_read_id:id.into()}).await?;
        }
        drop(tx);
        let (ut,ur)=mpsc::channel(8);
        ut.send(ParseOutput::Fasta(fasta("NR::NT::u/1".into(),"NAC"))).await?;
        ut.send(ParseOutput::Fasta(fasta("NR::NT::u/2".into(),"NN"))).await?;
        drop(ut);
        let (ntt,ntr)=mpsc::channel(1);let (nrt,nrr)=mpsc::channel(1);
        ntt.send(Arc::new(nt)).await?;nrt.send(Arc::new(nr)).await?;drop(ntt);drop(nrt);
        // Same component graph as refined production: identity envelope
        // fanout -> projection/file and taxid engine; unidentified fanout
        // -> raw file and taxid engine. This does not invoke run() itself.
        let (branches,done)=crate::utils::streams::fanout_to_channels(
            ReceiverStream::new(rx),2,"audit_raw_mapped",&config,StreamDataType::JustBytes).await?;
        artifact_done.push(done);
        let mut branches=branches.into_iter();
        let taxid_input=branches.next().unwrap();
        let (file_input,projection)=initial_records_to_fasta(branches.next().unwrap(),1);
        artifact_tasks.push(projection);
        artifact_tasks.push(crate::utils::fastx::write_fasta_stream_to_file(
            ReceiverStream::new(file_input),artifact_dir.path().join("refined_annotated_merged.fa"),
            config.clone(),StreamDataType::JustBytes,"audit_raw_mapped"));
        let (branches,done)=crate::utils::streams::fanout_to_channels(
            ReceiverStream::new(ur),2,"audit_raw_unidentified",&config,StreamDataType::JustBytes).await?;
        artifact_done.push(done);
        let mut branches=branches.into_iter();
        let unidentified_input=branches.next().unwrap();
        artifact_tasks.push(crate::utils::fastx::write_fasta_stream_to_file(
            ReceiverStream::new(branches.next().unwrap()),artifact_dir.path().join("refined_unidentified.fa"),
            config.clone(),StreamDataType::JustBytes,"audit_raw_unidentified"));
        let (mapped,combined,task)=generate_initial_taxid_fasta(
            config.clone(),ReceiverStream::new(taxid_input),ReceiverStream::new(unidentified_input),
            ntr,nrr,Arc::new(lineage)).await?;
        let (branches,done)=crate::utils::streams::fanout_to_channels(
            ReceiverStream::new(mapped),2,"audit_taxid_mapped",&config,StreamDataType::JustBytes).await?;
        artifact_done.push(done);
        let mut branches=branches.into_iter();
        let mapped=branches.next().unwrap();
        artifact_tasks.push(crate::utils::fastx::write_fasta_stream_to_file(
            ReceiverStream::new(branches.next().unwrap()),artifact_dir.path().join("refined_taxid_annot_mapped_only.fasta"),
            config.clone(),StreamDataType::JustBytes,"audit_taxid_mapped"));
        let (branches,done)=crate::utils::streams::fanout_to_channels(
            ReceiverStream::new(combined),2,"audit_taxid_combined",&config,StreamDataType::JustBytes).await?;
        artifact_done.push(done);
        let mut branches=branches.into_iter();
        let combined=branches.next().unwrap();
        artifact_tasks.push(crate::utils::fastx::write_fasta_stream_to_file(
            ReceiverStream::new(branches.next().unwrap()),artifact_dir.path().join("refined_taxid_annot.fasta"),
            config.clone(),StreamDataType::JustBytes,"audit_taxid_combined"));
        // Drain both outputs concurrently: production may use bounded channels.
        let drain=|mut rx:mpsc::Receiver<ParseOutput>|tokio::spawn(async move {
            let mut rows=BTreeMap::new();
            while let Some(item)=rx.recv().await {
                let ParseOutput::Fasta(record)=item else {panic!("Expected structured FASTA")};
                assert!(rows.insert(record.id().to_string(),String::from_utf8(record.seq().to_vec()).unwrap()).is_none(),
                    "Duplicate output header");
            }
            rows
        });
        let md=drain(mapped);let cd=drain(combined);
        task.await??;
        let mapped=md.await?;let combined=cd.await?;
        assert_eq!(mapped,expected,"mate-specific taxid header or sequence differs");
        let mut expected_combined=expected.clone();
        for (id,seq) in [("u/1","NAC"),("u/2","NN")] {
            expected_combined.insert(format!(
                "family_nr:-300:family_nt:-300:genus_nr:-200:genus_nt:-200:species_nr:-100:species_nt:-100:NR::NT::{}",id),seq.into());
        }
        assert_eq!(combined,expected_combined,"unidentified preservation/conformance");
        for task in artifact_tasks {task.await??;}
        for done in artifact_done {done.await??;}
        assert_eq!(tokio::fs::read(artifact_dir.path().join("refined_annotated_merged.fa")).await?,
            raw_expected,"Raw mapped file must preserve order, headers and sequence bytes");
        assert_eq!(tokio::fs::read(artifact_dir.path().join("refined_unidentified.fa")).await?,
            b">NR::NT::u/1\nNAC\n>NR::NT::u/2\nNN\n",
            "Unidentified mates must not be lost or sent to mapped output");
        // Independent strict two-line FASTA reader, preserving multiplicity
        // by rejecting duplicates before comparing exact header/sequence maps.
        for (filename,wanted) in [
            ("refined_taxid_annot_mapped_only.fasta",&expected),
            ("refined_taxid_annot.fasta",&expected_combined),
        ] {
            let bytes=tokio::fs::read(artifact_dir.path().join(filename)).await?;
            let text=std::str::from_utf8(&bytes)?;
            assert!(text.ends_with('\n'));
            let lines:Vec<_>=text.lines().collect();
            assert_eq!(lines.len(),wanted.len()*2,"{}",filename);
            let mut observed=BTreeMap::new();
            for pair in lines.chunks_exact(2) {
                let header=pair[0].strip_prefix('>').expect("Durable FASTA header");
                assert!(observed.insert(header.to_string(),pair[1].to_string()).is_none(),
                    "Duplicate durable record in {}",filename);
            }
            assert_eq!(&observed,wanted,"Durable artifact {}",filename);
        }
        // Production locator input is mapped-only, not the combined stream.
        for refined in [false,true] {
            let dir=tempfile::tempdir()?;
            let (lt,lr)=mpsc::channel(8);
            for (header,seq) in &mapped {lt.send(ParseOutput::Fasta(fasta(header.clone(),seq))).await?;}
            drop(lt);
            let (paths,tasks,receivers)=generate_taxid_locator(config.clone(),lr,dir.path().to_path_buf(),refined).await?;
            assert!(tasks.is_empty(), "Locator unexpectedly returned unfinished tasks");
            assert!(
                receivers.is_empty(),
                "Locator unexpectedly returned completion receivers"
            );
            assert_eq!(paths.len(),13);
            for path in &paths {assert!(path.is_file(),"Missing artifact {}",path.display());}
            let prefix=if refined {"refined_"} else {""};
            // Build combined oracle from FASTA bytes, not component JSON.
            let mut expected_combined_locations = Vec::new();
            for level in ["species","genus","family"] {
                for source in ["nt","nr"] {
                    let suffix=if level=="species" {source.to_string()} else {format!("{}_{}",level,source)};
                    let bytes=tokio::fs::read(dir.path().join(format!("{}taxid_annot_sorted_{}.fasta",prefix,suffix))).await?;
                    let text=std::str::from_utf8(&bytes)?;
                    let lines:Vec<_>=text.lines().collect();assert_eq!(lines.len(),mapped.len()*2);
                    let field=format!("{}_{}",level,source);
                    // Independent header parser; do not call production get_taxid.
                    let taxid=|header:&str| -> i32 {
                        let parts:Vec<_>=header.split(':').collect();
                        let index=parts.iter().position(|x|*x==field).expect("Missing taxonomy field");
                        parts[index+1].parse().unwrap()
                    };
                    let mut observed=BTreeMap::new();let mut ranges:BTreeMap<i32,(u64,u64)>=BTreeMap::new();
                    let mut pos=0u64;let mut previous=i32::MIN;
                    for pair in lines.chunks_exact(2) {
                        let header=pair[0].strip_prefix('>').expect("FASTA header");
                        let t=taxid(header);assert!(t>=previous,"Not numerically sorted");previous=t;
                        assert!(observed.insert(header.to_string(),pair[1].to_string()).is_none());
                        let size=(pair[0].as_bytes().len()+1+pair[1].as_bytes().len()+1) as u64;
                        ranges.entry(t).and_modify(|v|v.1=pos+size-1).or_insert((pos,pos+size-1));
                        pos+=size;
                    }
                    assert_eq!(pos,bytes.len() as u64);
                    assert_eq!(observed,mapped,"Sorted artifact lost/changed records");
                    for (&taxid, &(first_byte, last_byte)) in &ranges {
                        expected_combined_locations.push(serde_json::json!({
                            "taxid": taxid,
                            "first_byte": first_byte,
                            "last_byte": last_byte,
                            "hit_type": source.to_uppercase(),
                        }));
                    }
                    let loc:Vec<serde_json::Value>=serde_json::from_slice(&tokio::fs::read(
                        dir.path().join(format!("{}taxid_locations_{}.json",prefix,suffix))).await?)?;
                    assert_eq!(loc.len(),ranges.len());
                    let mut seen=std::collections::HashSet::new();
                    for row in loc {
                        let t=row["taxid"].as_i64().expect("taxid") as i32;assert!(seen.insert(t));
                        let start=row["first_byte"].as_u64().expect("first_byte");
                        let end=row["last_byte"].as_u64().expect("last_byte");
                        assert_eq!((start,end),ranges[&t],"Inclusive byte range");
                        assert_eq!(row["hit_type"],source.to_uppercase());
                        let slice=std::str::from_utf8(&bytes[start as usize..=end as usize])?;
                        assert!(slice.starts_with('>'));assert!(slice.ends_with('\n'));
                        for header in slice.lines().step_by(2) {assert_eq!(taxid(&header[1..]),t);}
                    }
                }
            }
            // Contract: concatenate species NT/NR, genus NT/NR, family
            // NT/NR ranges, retaining each component's local byte offsets.
            // No rank field exists: consumers must know the rank/source context.
            // Equality is ordered and multiplicity-preserving, not set equality.
            let combined_locations: Vec<serde_json::Value> = serde_json::from_slice(
                &tokio::fs::read(dir.path().join(format!(
                    "{}taxid_locations_combined.json", prefix
                ))).await?
            )?;
            assert_eq!(combined_locations, expected_combined_locations,
                "Combined locator must preserve all six component ranges, order, and local offsets");
            let combined_path = dir.path().join(format!("{}taxid_locations_combined.json", prefix));
            assert_eq!(paths.last(), Some(&combined_path));
        }
    }
    Ok(())
}

#[test]
fn integration_combined_locator_preserves_duplicates_and_empty_inputs() -> Result<()> {
    use crate::utils::taxonomy::combine_taxon_loc_json;
    let dir = tempfile::tempdir()?;
    let row = serde_json::json!({"taxid": 42, "first_byte": 0, "last_byte": 17, "hit_type": "NT"});
    let other = serde_json::json!({"taxid": 42, "first_byte": 0, "last_byte": 9, "hit_type": "NR"});
    let inputs = [vec![row.clone()], vec![], vec![row.clone(), other.clone()]];
    let mut paths = Vec::new();
    for (i, rows) in inputs.iter().enumerate() {
        let path = dir.path().join(format!("{}.json", i));
        std::fs::write(&path, serde_json::to_vec(rows)?)?;
        paths.push(path);
    }
    let output = dir.path().join("combined.json");
    combine_taxon_loc_json(paths.clone(), output.clone())?;
    let actual: Vec<serde_json::Value> = serde_json::from_slice(&std::fs::read(&output)?)?;
    assert_eq!(actual, vec![row.clone(), row, other], "Never deduplicate across ranks or rebase offsets");
    combine_taxon_loc_json(Vec::new(), output.clone())?;
    let actual: Vec<serde_json::Value> = serde_json::from_slice(&std::fs::read(&output)?)?;
    assert!(actual.is_empty());
    std::fs::write(&paths[0], b"not JSON")?;
    assert!(combine_taxon_loc_json(paths, output).is_err());
    Ok(())
}
