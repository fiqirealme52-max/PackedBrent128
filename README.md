# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fiqirealme52-max/PackedBrent128/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/fiqirealme52-max/PackedBrent128/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Faktorisasi sampai 128 bilangan bulat (2 .. 2^62-1) menjadi faktor prima,
secepat mungkin dalam Python murni (stdlib saja, satu CPU).

## Cara kerja

1. **Cache duplikat** — nilai X yang sama hanya difaktorkan sekali.
2. **Trial division primorial-gcd** — prima sampai batas tertentu
   dikelompokkan; per kelompok dihitung `gcd(n, produk kelompok)` dan
   faktor hanya diekstrak saat gcd > 1. Residual yang lebih kecil dari
   kuadrat prima berikutnya langsung terbukti prima.
3. **Cek kuadrat sempurna** (`isqrt`) untuk residual, penting buat
   prime powers seperti kuadrat prima besar.
4. **Miller-Rabin deterministik** untuk < 2^64 (set 7 basis yang terbukti;
   set lebih kecil yang juga terbukti dipakai di bawah ambangnya), jadi
   strong pseudoprimes dan bilangan Carmichael tetap tertolak benar.
5. **Pollard-Brent terpaket (CRT packing)** — residual komposit
   dikelompokkan; satu walk Brent berjalan modulo produk grup, batch gcd
   berkala, komponen yang ketemu faktornya langsung dikeluarkan dari grup
   sehingga modulus menyusut. Komponen bandel di-backtrack sendiri lalu
   dicoba ulang dengan konstanta lain.
6. **Stage Pollard p-1 + Williams p+1** di awal walk untuk residual
   besar: p-1 memakai eksponensiasi `pow` bawaan (loop C) dengan
   eksponen lcm(1..5000) yang dipecah per blok dan gcd dicek antarblok;
   p+1 memakai Lucas ladder dengan parameter yang Jacobi-nya -1 untuk
   komponen terbanyak. Di simulator lokal (36 test campuran 128 angka),
   kedua stage menurunkan rata-rata dari ~173 ms menjadi ~145 ms/test;
   tanpa packing (grup 1) rata-rata ~18% lebih lambat.

Semua deterministik: konstanta tetap, tanpa randomness, dua run
byte-identical.

## Cara jalan

Grader: program membaca satu-satunya file `/input/<id>.in` dan menulis
`/output/<id>.out`.

```
python3 -P -s main.py
```

Tanpa `/input`, program membaca stdin dan menulis stdout:

```
echo "3
360
999999937
1000000016000000063" | python3 -P -s main.py
```

Input: baris pertama N (1..128), lalu N integer X. Output: N baris,
faktor prima X non-decreasing dipisah spasi tunggal, repetisi ditulis.
