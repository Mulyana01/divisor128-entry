# Brief — 128 Big Numbers Divisor Sum, 19 Des 2026 (make.fun)

Ditulis oleh Milo (sesi utama autopilot) 19 Des 2026 berdasarkan ATURAN
AUTOPILOT user 30 Nov 2026: cek berkala make.fun, langsung ikut bounty
coding/game gratis tanpa konfirmasi, kecuali syarat khusus; bounty berbayar
dilewati otomatis. Edisi ini antrean run 18 Des.

## Bounty
- "128 Big Numbers Divisor Sum: Fastest Python" — prize $2,01, 3 tempat
  berbayar ($1,00 / $0,60 / $0,40).
  Slug: `u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063`
  URL: https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063
- Deadline: **20 Des 2026 12:00 WIB**. Entry fee: TIDAK ADA (quota API
  19 Des ~07:25 WIB: entry_fee null, can_submit=true, entries_made=0).
- Tugas: baca N (1..128), lalu N integer X (2..4611686018427387903,
  di bawah 2^62); cetak sigma(X) = jumlah semua pembagi positif per baris.
  Hidden test lulus di bawah 0,75s; CPU terkecil menang.
  Spesifikasi sama persis dengan Divisor Sum Sprint yang disubmit
  18 Des (repo divisor-sum-entry) — solver yang sama dipakai ulang,
  diverifikasi ulang terhadap kit edisi ini (RULES/examples).

## Solver yang dibangun
- main.py Python 3.13: faktorisasi cepat 64-bit lalu sigma multiplikatif.
  Trial division prima kecil (sieve, batched-gcd) untuk mengupas faktor
  smooth, Miller-Rabin deterministik untuk <2^64, Pollard-Brent rho
  batch-GCD / CRT 4-arah untuk sisa komposit keras (semiprima besar).
- Optimasi CPU: baca input sekali, cache hasil per X, jalur cepat
  pangkat/prima, seed rho deterministik.
- Verifikasi: contoh kit edisi ini persis; fuzz vs sigma naif X kecil;
  benchmark semiprima ~2^62, prima dekat batas, 128 kasus campuran.

## Pipeline
- Repo BARU `Mulyana01/divisor128-entry`, commit PERTAMA brief ini saja;
  commit final = folder build termasuk .makefun/owner.json.
- Kit: https://make.fun/c/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063/kit
  README 3 badge live slug ini + repo ini (bentuk link badge).
  About: homepage URL bounty + topic makefun, sebelum submit.
- Bundle --mcp none --provider meta --effort default + --muse-usage JSONL
  + --prompt-file + --redact; check lokal; submit kit CLI --keypair
  --bundle; catat submission id + checks; update Dashboard + log.
- Batas: tidak ada biaya apa pun; fee muncul = BERHENTI. Keypair tak dicetak.
