// Included inside the existing cfg(test) module; no production code changes.
#[tokio::test]
async fn integration_merged_nt_nr_precedence_and_counts() -> Result<()> {
    use crate::utils::blast::{compute_merged_taxon_counts, ContigSummaryEntry};
    // (ID, original species flag, contig species flag, effective hit taxid).
    // Winners below are explicit fixture expectations, not the merge predicate.
    let nt = vec![
        ("x/1",11,33,33), // both contigs: NT wins
        ("x/2",11,0,11),  // NR contig beats NT read
        ("a/1",11,0,11),  // NT read beats NR read
        ("b/1",11,0,11),  // NT only
        ("d/1",-1,33,33), // NT contig wins even without original species
        ("e/1",-1,0,-1),  // NR read rescues no-positive-NT-evidence case
    ];
    let nr = vec![
        ("x/1",22,22,22),
        ("x/2",22,22,22),
        ("a/1",22,0,22),
        ("c/2",22,0,22),  // NR only, different mate suffix
        ("d/1",22,0,22),
        ("e/1",22,0,22),
    ];
    let expected = vec![
        ("x/1","NT",33,7u64), ("x/2","NR",22,7),
        ("a/1","NT",11,2), ("b/1","NT",11,3),
        ("c/2","NR",22,5), ("d/1","NT",33,11),
        ("e/1","NR",22,13),
    ];
    let make_pairs = |rows: Vec<(&str,i32,i32,i32)>, source: &str| {
        rows.into_iter().enumerate().map(|(seq,(id,read,contig,hit))| {
            let acc=format!("{}_{}",source,id.replace('/',"_"));
            let (alen,pident,ev)=if source=="NT" {(90,98, "1e-20")} else {(30,80,"1e-10")};
            let dedup=format!("{}\t{}\t{}\t{}\t0\t0\t1\t{}\t1\t{}\t{}\t100\n",
                id,acc,pident,alen,alen,alen,ev).into_bytes();
            let mut summary=format!("{}\t1\t{}\t{}\t{}\t111\t1111",id,hit,acc,read);
            if contig>0 {summary.push_str(&format!("\tCONTIG_{}\tCA\t{}\t111\t1111",source,contig));}
            summary.push('\n');
            ReducedRead{seq:seq as u64,dedup,summary:summary.into_bytes(),accession:acc}
        }).collect::<Vec<_>>()
    };
    // Repeat with reversed input order: decisions and counts must not depend
    // on arrival order, and M8/summary association must remain locked.
    for reverse in [false,true] {
        let dir=tempfile::tempdir()?;
        let mut config=(*create_test_run_config()).clone();
        config.out_dir=dir.path().to_path_buf();
        config.base_buffer_size=16;
        let config=Arc::new(config);
        let clusters=Arc::new(DashMap::new());
        for (id,size) in [("x",7),("a",2),("b",3),("c",5),("d",11),("e",13)] {
            clusters.insert(id.into(),ClusterInfo{size,members:Vec::new()});
        }
        let lineage=Arc::new(AHashMap::from_iter([
            (11,[11,111,1111]),(22,[22,111,1111]),(33,[33,111,1111]),
        ]));
        let mut nt_rows=nt.clone();let mut nr_rows=nr.clone();
        if reverse {nt_rows.reverse();nr_rows.reverse();}
        let nt_pairs=tokio_stream::iter(make_pairs(nt_rows,"NT"));
        let nr_pairs=tokio_stream::iter(make_pairs(nr_rows,"NR"));
        let entry=|taxid,source:&str,items:Vec<(&str,u64)>|ContigSummaryEntry{
            taxid,tax_level:1,count_type:source.into(),
            contig_counts:items.into_iter().map(|(k,v)|(k.to_string(),v)).collect(),
        };
        let m8_path=dir.path().join("merged.m8");
        let hit_path=dir.path().join("merged.hitsummary.tab");
        let count_path=dir.path().join("counts.json");
        let contig_path=dir.path().join("contigs.json");
        let (counts,contigs,tasks)=compute_merged_taxon_counts(
            config,nt_pairs,vec![entry(11,"NT",vec![("shared",7),("nt_only",2)])],
            nr_pairs,vec![entry(22,"NR",vec![("shared",99),("nr_only",5)]),
                          entry(33,"NR",vec![("shared",88)])],
            lineage,Arc::new(|_:&[i32]|true),clusters,
            m8_path.clone(),hit_path.clone(),count_path.clone(),contig_path.clone()).await?;
        for task in tasks {task.await??;}
        let m8=tokio::fs::read_to_string(m8_path).await?;
        let hits=tokio::fs::read_to_string(hit_path).await?;
        let mrows:Vec<_>=m8.lines().collect();let hrows:Vec<_>=hits.lines().collect();
        assert_eq!(mrows.len(),expected.len());assert_eq!(hrows.len(),expected.len());
        let mut observed=HashMap::new();
        for (m,h) in mrows.iter().zip(&hrows) {
            let mf:Vec<_>=m.split('\t').collect();let hf:Vec<_>=h.split('\t').collect();
            assert_eq!(hf.len(),8,"merged schema must contain source, not contig fields");
            assert_eq!(mf[0],hf[0],"durable M8/summary order differs");
            assert_eq!(mf[1],hf[3],"selected accession differs");
            assert!(observed.insert(hf[0],(hf[7],hf[2].parse::<i32>()?,mf[1])).is_none());
        }
        for &(id,source,taxid,_) in &expected {
            let v=observed[id];assert_eq!(v.0,source,"source for {}",id);
            assert_eq!(v.1,taxid,"taxid for {}",id);
            assert_eq!(v.2,format!("{}_{}",source,id.replace('/',"_")));
        }
        // Independent arithmetic over the explicit winner list. Check every
        // emitted rank, source set, weight, metric and base-count field.
        let mut oracle:HashMap<(u8,i32),(u64,u64,u64,f64,f64,f64,std::collections::BTreeSet<String>)>=HashMap::new();
        for &(_,source,taxid,weight) in &expected {
            let (raw_len,pident,logev) = if source=="NT" {(90u64,98.0,-20.0)} else {(30u64,80.0,-10.0)};
            for (rank,taxon) in [(1u8,taxid),(2,111),(3,1111)] {
                let e=oracle.entry((rank,taxon)).or_default();
                e.0+=1;e.1+=weight;e.2+=raw_len*weight;
                e.3+=pident;e.4+=90.0;e.5+=logev;e.6.insert(source.into());
            }
        }
        assert_eq!(counts.len(),oracle.len());
        let mut seen=std::collections::HashSet::new();
        for row in &counts {
            let key=(row.tax_level,row.tax_id);assert!(seen.insert(key));
            let e=&oracle[&key];let n=e.0 as f64;
            assert_eq!(row.unique_count,e.0);assert_eq!(row.nonunique_count,e.1);
            assert_eq!(row.count,e.1);assert_eq!(row.base_count,e.2);
            assert!((row.dcr-e.1 as f64/n).abs()<1e-10);
            assert!((row.percent_identity-e.3/n).abs()<1e-10);
            assert!((row.alignment_length-e.4/n).abs()<1e-10);
            assert!((row.e_value-e.5/n).abs()<1e-10);
            assert_eq!(row.count_type,"merged_NT_NR");
            let sources:std::collections::BTreeSet<_>=row.source_count_type.clone().unwrap().into_iter().collect();
            assert_eq!(sources,e.6);
        }
        let disk_counts:Vec<serde_json::Value>=serde_json::from_slice(&tokio::fs::read(count_path).await?)?;
        // Compare through the same JSON serialization/parsing boundary as disk.
        // The independent arithmetic checks above retain their numeric tolerance.
        let returned: Vec<serde_json::Value> =
            serde_json::from_slice(&serde_json::to_vec(&counts)?)?;
        assert_eq!(disk_counts, returned);
        assert_eq!(contigs.len(),2);
        assert_eq!(contigs[0].contig_counts,HashMap::from([("shared".into(),7),("nt_only".into(),2)]));
        assert_eq!(contigs[1].contig_counts,HashMap::from([("nr_only".into(),5)]));
        assert!(contigs.iter().all(|e|e.count_type=="merged_NT_NR"));
        let disk_contigs:serde_json::Value=serde_json::from_slice(&tokio::fs::read(contig_path).await?)?;
        assert_eq!(disk_contigs,serde_json::to_value(&contigs)?);
    }
    Ok(())
}
