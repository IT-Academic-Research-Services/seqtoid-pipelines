// External CPU-tool audit. Run explicitly on EC2 after committing on laptop.
#[tokio::test]
#[ignore = "requires mmseqs on PATH; optional MMSEQS_AUDIT_NR database"]
async fn integration_mmseqs_external_mate_roundtrip() -> Result<()> {
    use std::collections::HashSet;
    use std::process::Command;
    let root = std::env::var("MMSEQS_AUDIT_ROOT")?;
    let dir = tempfile::Builder::new().prefix("mmseqs-mate-audit-").tempdir_in(root)?;
    let dir = dir.keep(); // Keep logs and outputs even on failure.
    eprintln!("MMseqs audit artifacts: {}", dir.display());
    let run = |args: Vec<String>, label: &str| -> Result<()> {
        let result = Command::new("mmseqs").args(&args).output()?;
        std::fs::write(dir.join(format!("{}.stdout",label)), &result.stdout)?;
        std::fs::write(dir.join(format!("{}.stderr",label)), &result.stderr)?;
        std::fs::write(dir.join(format!("{}.args",label)), format!("{:?}\n",args))?;
        anyhow::ensure!(result.status.success(), "MMseqs {} failed: {}; logs in {}", label,result.status,dir.display());
        Ok(())
    };
    let path = |name:&str| dir.join(name).to_string_lossy().into_owned();
    // Two unrelated, non-low-complexity peptides; DNA queries translate exactly.
    let proteins = ["MKWVTFISLLFLFSSAYSRGVFRRDTHKSEIAHRFKDLGEQHFKGLVLIAFSQYLQKCPY",
                    "MARGKKIGYSAPRQTKEAIEKLAEAGVEVEVKPANDKPVKAAAEAGVEVEVKPANDKPVK"];
    let dna = |p:&str| -> String {p.chars().map(|aa|match aa {
        'A'=>"GCT",'C'=>"TGT",'D'=>"GAT",'E'=>"GAA",'F'=>"TTT",'G'=>"GGT",
        'H'=>"CAT",'I'=>"ATT",'K'=>"AAA",'L'=>"CTG",'M'=>"ATG",'N'=>"AAT",
        'P'=>"CCT",'Q'=>"CAA",'R'=>"CGT",'S'=>"TCT",'T'=>"ACT",'V'=>"GTT",
        'W'=>"TGG",'Y'=>"TAT",_=>panic!("unsupported amino acid")}).collect()};
    let a=dir.join("r1.fastq");let b=dir.join("r2.fastq");let query=dir.join("query.fastq");
    for (file,protein) in [(&a,proteins[0]),(&b,proteins[1])] {
        let seq=dna(protein);
        std::fs::write(file,format!("@pair description\n{}\n+\n{}\n",seq,"I".repeat(seq.len())))?;
    }
    write_mmseqs_query_fastq(a,Some(b),&query).await?;
    std::fs::write(dir.join("target.faa"),format!(">TARGET1\n{}\n>TARGET2\n{}\n",proteins[0],proteins[1]))?;
    run(vec!["version".into()],"version")?;
    run(vec!["createdb".into(),path("query.fastq"),path("queryDB"),"--dbtype".into(),"2".into()],"query_createdb")?;
    run(vec!["createdb".into(),path("target.faa"),path("targetDB"),"--dbtype".into(),"1".into()],"target_createdb")?;
    let execute = |target:String,label:&str| -> Result<HashSet<(String,String)>> {
        let result=path(&format!("{}_result",label));let m8=path(&format!("{}.m8",label));
        run(vec!["search".into(),path("queryDB"),target.clone(),result.clone(),path(&format!("{}_tmp",label)),
            "--search-type".into(),"2".into(),"--threads".into(),"2".into(),"-e".into(),"0.001".into()],&format!("{}_search",label))?;
        run(vec!["convertalis".into(),path("queryDB"),target,result,m8.clone(),"--format-output".into(),
            "query,target,pident,alnlen,mismatch,gapopen,qstart,qend,tstart,tend,evalue,bits".into()],&format!("{}_convertalis",label))?;
        let mut hits=HashSet::new();
        for line in std::fs::read_to_string(m8)?.lines() {
            let f:Vec<_>=line.split('\t').collect();anyhow::ensure!(f.len()==12,"Expected 12-column M8");
            anyhow::ensure!(matches!(f[0],"pair/1"|"pair/2"),"Lost/changed mate query: {}",f[0]);
            hits.insert((f[0].into(),f[1].into()));
        }
        Ok(hits)
    };
    let hits=execute(path("targetDB"),"synthetic")?;
    anyhow::ensure!(hits.contains(&("pair/1".into(),"TARGET1".into())),"Missing R1 exact target");
    anyhow::ensure!(hits.contains(&("pair/2".into(),"TARGET2".into())),"Missing R2 exact target");
    if let Ok(nr)=std::env::var("MMSEQS_AUDIT_NR") {
        let hits=execute(nr,"nr_smoke")?;
        eprintln!("NR smoke: {} query-target pairs; zero hits is NOT provenance validation",hits.len());
    }
    Ok(())
}
