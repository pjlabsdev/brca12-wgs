//! The MCP server (brca12-wgs mcp): start it, call every tool, read a manual page; a run on a missing
//! input fails with its error code in status and log.
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::process::{Command, Stdio};

#[test]
fn every_tool_answers() {
    let dir = std::env::temp_dir().join(format!("brca12-mcp-{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let prefix = dir.join("S1").to_string_lossy().into_owned();
    let mut child = Command::new(env!("CARGO_BIN_EXE_brca12-wgs")).arg("mcp").stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
    let mut inp = child.stdin.take().unwrap();
    let mut out = BufReader::new(child.stdout.take().unwrap());
    let mut id = 0;
    let mut ask = |method: &str, params: Value| -> Value {
        id += 1;
        writeln!(inp, "{}", json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params})).unwrap();
        let mut l = String::new();
        out.read_line(&mut l).unwrap();
        let v: Value = serde_json::from_str(&l).unwrap();
        assert_eq!(v["id"], id);
        v
    };
    let init = ask("initialize", json!({"protocolVersion": "2025-06-18"}));
    assert_eq!(init["result"]["serverInfo"]["name"], "brca12-wgs");
    let tools: Vec<String> = ask("tools/list", json!({}))["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    for t in ["run_start", "run_status", "run_cancel", "result_read", "log_read", "explain", "version"] {
        assert!(tools.iter().any(|x| x == t), "tool {t} missing");
    }
    let call = |ask: &mut dyn FnMut(&str, Value) -> Value, name: &str, args: Value| ask("tools/call", json!({"name": name, "arguments": args}))["result"].clone();
    let v = call(&mut ask, "version", json!({}));
    assert_eq!(v["structuredContent"]["result_schema"], "genome.brca12.v2");
    // a run on an input that does not exist ends with BW-E010
    let r = call(&mut ask, "run_start", json!({"inputs": [dir.join("missing.bam").to_string_lossy()], "prefix": prefix, "reference": dir.join("missing.fa").to_string_lossy()}));
    let run_id = r["structuredContent"]["run_id"].as_str().unwrap().to_string();
    let mut st = Value::Null;
    for _ in 0..100 {
        st = call(&mut ask, "run_status", json!({"run_id": run_id}));
        if st["structuredContent"]["state"] != "running" {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(st["structuredContent"]["state"], "failed", "{st}");
    assert_eq!(st["structuredContent"]["error"]["code"], "BW-E010", "{st}");
    // run_cancel on an ended run
    let c = call(&mut ask, "run_cancel", json!({"run_id": run_id}));
    assert_eq!(c["structuredContent"]["stopped"], false);
    // a log written by hand: log_read and explain find a decision
    std::fs::write(format!("{prefix}.log.jsonl"), [
        json!({"schema": "genome.log.v1", "seq": 1, "t": 0.0, "kind": "header", "tool": "brca12-wgs"}),
        json!({"schema": "genome.log.v1", "seq": 2, "t": 1.0, "kind": "decision", "step": "result", "subject": "BRCA1", "decision": "none", "reason": "no finding", "values": {}}),
        json!({"schema": "genome.log.v1", "seq": 3, "t": 1.0, "kind": "trace", "element": "chr17:43064827", "what": "called", "values": {"qual": 34.4}}),
    ].iter().map(|v| v.to_string() + "\n").collect::<String>()).unwrap();
    let l = call(&mut ask, "log_read", json!({"prefix": prefix, "kind": "decision"}));
    assert_eq!(l["structuredContent"]["matched"], 1);
    let e = call(&mut ask, "explain", json!({"prefix": prefix, "element": "BRCA1"}));
    assert_eq!(e["structuredContent"]["summary"][0], "BRCA1: none because no finding");
    let e = call(&mut ask, "explain", json!({"prefix": prefix, "element": "chr17:43064830"}));
    assert_eq!(e["structuredContent"]["trace"][0]["what"], "called");
    let rr = call(&mut ask, "result_read", json!({"prefix": prefix}));
    assert_eq!(rr["isError"], true);
    let m = ask("resources/read", json!({"uri": "brca12-wgs://manual/errors"}));
    assert!(m["result"]["contents"][0]["text"].as_str().unwrap().contains("BW-E010"));
    drop(inp);
    let _ = child.wait();
    let _ = std::fs::remove_dir_all(&dir);
}
