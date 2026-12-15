// Loads the DuckDB-Wasm build of the extension in DuckDB-Wasm, under Node, and runs its functions.
//
//   EXTENSION=build/wasm_eh/release/immunum.duckdb_extension.wasm node --test test/wasm/test_wasm.mjs
//
// DuckDB-Wasm fetches an extension from a repository URL, as <repository>/<DuckDB version>/<platform>/
// <name>.duckdb_extension.wasm, so the test serves the file from a throwaway local HTTP repository.
// `@duckdb/duckdb-wasm` is pinned to a build of exactly the DuckDB version the extension is built for
// (TARGET_DUCKDB_VERSION in the Makefile): a C API extension only loads in that version. Node runs the
// `wasm_eh` platform; `wasm_mvp` and `wasm_threads` are built in CI but not loaded.
import assert from "node:assert/strict";
import { readFileSync } from "node:fs";
import { createRequire } from "node:module";
import { dirname, join } from "node:path";
import { after, before, describe, test } from "node:test";
import { fileURLToPath } from "node:url";
import { Worker } from "node:worker_threads";

const require = createRequire(import.meta.url);
const duckdb = require("@duckdb/duckdb-wasm/dist/duckdb-node-blocking.cjs");
const dist = dirname(require.resolve("@duckdb/duckdb-wasm/dist/duckdb-node-blocking.cjs"));

const here = dirname(fileURLToPath(import.meta.url));
const extensionPath = process.env.EXTENSION ?? join(here, "../../build/wasm_eh/release/immunum.duckdb_extension.wasm");
const PLATFORM = "wasm_eh";

const HEAVY =
  "QVQLVQSGAEVKRPGSSVTVSCKASGGSFSTYALSWVRQAPGRGLEWMGGVIPLLTITNYAPRFQGRITITADRSTSTAYLELNSLRPEDTAVYYCAREGTTGKPIGAFAHWGQGTLVTVSS";
const KAPPA =
  "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK";

let server;
let conn;

// The repository's HTTP server runs in a worker: DuckDB-Wasm's blocking API fetches the extension
// synchronously, so a server on this thread could never answer it
const SERVER = `
  const { createServer } = require("node:http");
  const { parentPort, workerData: { route, extension } } = require("node:worker_threads");
  const server = createServer((req, res) => {
    if (req.url === route) {
      res.writeHead(200, { "content-type": "application/wasm", "content-length": extension.length });
      res.end(extension);
    } else {
      res.writeHead(404).end();
    }
  });
  server.listen(0, "127.0.0.1", () => parentPort.postMessage(server.address().port));
`;

// The rows of a query as plain objects, 64-bit integers as numbers
function query(sql) {
  return conn
    .query(sql)
    .toArray()
    .map((row) =>
      Object.fromEntries(
        Object.entries(row.toJSON()).map(([k, v]) => [k, typeof v === "bigint" ? Number(v) : v]),
      ),
    );
}

before(async () => {
  const bundle = { mainModule: join(dist, "duckdb-base.wasm"), mainWorker: null };
  const db = await duckdb.createDuckDB(
    { mvp: bundle, eh: bundle, base: bundle },
    new duckdb.VoidLogger(),
    duckdb.NODE_RUNTIME,
  );
  await db.instantiate(() => {});
  db.open({ allowUnsignedExtensions: true });
  conn = db.connect();

  const [{ version, platform }] = query("SELECT version() AS version, (SELECT platform FROM pragma_platform()) AS platform");
  assert.equal(platform, PLATFORM, "DuckDB-Wasm is not the platform the extension is built for");

  const workerData = {
    extension: readFileSync(extensionPath),
    route: `/${version}/${PLATFORM}/immunum.duckdb_extension.wasm`,
  };
  server = new Worker(SERVER, { eval: true, workerData });
  const port = await new Promise((resolve, reject) => {
    server.once("message", resolve);
    server.once("error", reject);
  });

  query(`SET custom_extension_repository = 'http://127.0.0.1:${port}'`);
  query("INSTALL immunum");
  query("LOAD immunum");
});

after(async () => {
  conn?.close();
  await server?.terminate();
});

describe("immunum in DuckDB-Wasm", () => {
  test("numbers a heavy and a kappa chain, and reports what it can't number", () => {
    const rows = query(`
      SELECT id, n.chain AS chain, n.scheme AS scheme, len(n.numbering) AS positions,
             n.query_start AS query_start, n.query_end AS query_end, n IS NULL AS is_null, n.error_kind AS error_kind
      FROM (SELECT id, immunum_number(sequence, ['IGH', 'IGK', 'IGL'], 'IMGT') AS n FROM (VALUES
              (1, '${HEAVY}'), (2, '${KAPPA}'), (3, 'AAAAAAAAAAAAAAAAAAAAAAAAAAAAAA'), (4, 'X1'), (5, NULL)
            ) t(id, sequence))
      ORDER BY id`);
    assert.deepEqual(rows, [
      { id: 1, chain: "H", scheme: "IMGT", positions: 122, query_start: 0, query_end: 121, is_null: false, error_kind: null },
      { id: 2, chain: "K", scheme: "IMGT", positions: 107, query_start: 0, query_end: 106, is_null: false, error_kind: null },
      { id: 3, chain: null, scheme: null, positions: null, query_start: null, query_end: null, is_null: false, error_kind: "low_confidence" },
      { id: 4, chain: null, scheme: null, positions: null, query_start: null, query_end: null, is_null: false, error_kind: "invalid_sequence" },
      { id: 5, chain: null, scheme: null, positions: null, query_start: null, query_end: null, is_null: true, error_kind: null },
    ]);
  });

  test("the numbered residues rebuild the sequence", () => {
    const [row] = query(`
      SELECT list_reduce(list_transform(n.numbering, lambda r: r.residue), lambda a, b: a || b) = '${HEAVY}' AS rebuilt,
             n.numbering[1].position AS first, n.numbering[-1].position AS last
      FROM (SELECT immunum_number('${HEAVY}', ['H'], 'IMGT') AS n)`);
    assert.equal(row.rebuilt, true);
    assert.equal(row.first, "1");
    assert.equal(row.last, "128");
  });

  test("segments a sequence into regions that concatenate back to it", () => {
    const [row] = query(`
      SELECT s.prefix || s.fr1 || s.cdr1 || s.fr2 || s.cdr2 || s.fr3 || s.cdr3 || s.fr4 || s.postfix = '${HEAVY}' AS whole,
             length(s.cdr3) > 0 AS has_cdr3, s.error_kind AS error_kind
      FROM (SELECT immunum_segment('${HEAVY}', ['H'], 'IMGT') AS s)`);
    assert.deepEqual(row, { whole: true, has_cdr3: true, error_kind: null });
  });

  test("finds both domains of an scFv", () => {
    const rows = query(`
      SELECT unnest(list_transform(immunum_number_domains('${HEAVY}GGGGSGGGGSGGGGS${KAPPA}', ['H', 'K'], 'IMGT'), lambda d: d.chain)) AS chain`);
    assert.deepEqual(rows.map((r) => r.chain), ["H", "K"]);
  });

  test("numbers a chunk past a block boundary in order, on the one thread DuckDB-Wasm has", () => {
    // 5,000 rows, mixing chains, failures and NULLs, so a row landing in another row's place would show
    const rows = query(`
      SELECT i, n.chain AS chain, n.error_kind AS error_kind, n IS NULL AS is_null
      FROM (SELECT i, immunum_number(CASE i % 4 WHEN 0 THEN '${HEAVY}' WHEN 1 THEN '${KAPPA}' WHEN 2 THEN repeat('A', 30 + i % 50) ELSE NULL END,
                                     ['IGH', 'IGK', 'IGL'], 'IMGT') AS n
            FROM range(5000) r(i))
      ORDER BY i`);
    assert.equal(rows.length, 5000);
    for (const { i, chain, error_kind, is_null } of rows) {
      const kind = i % 4;
      assert.equal(chain, kind === 0 ? "H" : kind === 1 ? "K" : null, `row ${i}`);
      assert.equal(error_kind, kind === 2 ? "low_confidence" : null, `row ${i}`);
      assert.equal(is_null, kind === 3, `row ${i}`);
    }
  });

  test("rejects an unknown chain or scheme when the query is bound", () => {
    assert.throws(() => query(`SELECT immunum_number('${HEAVY}', ['nope'], 'IMGT')`));
    assert.throws(() => query(`SELECT immunum_number('${HEAVY}', ['H'], 'nope')`));
  });
});
