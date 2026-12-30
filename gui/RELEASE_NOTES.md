Finds genes in the genome of a eukaryote, in a window, without a terminal. For 64-bit Windows 10 (version 1903) or later with at least 16 GB of memory.

**Install.** Download and open the file that ends in `setup.exe`. It needs no administrator rights. The app is not signed, so the browser may hold the download back as dangerous or uncommon: compare the file with `SHA256SUMS.txt` (`Get-FileHash` in PowerShell shows its checksum), then choose to keep it in the browser's download list. Do not keep it if the checksum differs. For the same reason Windows shows "Windows protected your PC": choose **More info**, then **Run anyway**. At the first start the app downloads about 3 GB and needs about 8 GB of disk space.

**What it does.** It predicts genes from a genome (FASTA). With RNA-seq reads it also corrects and adds genes. Where reads confirm introns, the gene that agrees with them best is chosen, whatever the prediction models prefer. Proteins of related species can be added as further evidence. Runs with RNA-seq take much longer. AUGUSTUS can be switched on as one more predictor: it learns from genes that are certain in the genome itself, and needs at least 50 of them. It is off by default, because it adds more wrong genes than it recovers: in a copepod it halved the missed loci (9% to 4%) but lowered the exon F1 from 82.7 to 77.6.

**Limits.** An NVIDIA graphics card is not used. Tiberius, the first predictor, has no model for many groups, such as nematodes, crustaceans, molluscs and red algae. For these the app uses Vipsania, with AUGUSTUS if you switch it on, and RNA-seq reads are needed. Proteins without RNA-seq do not change the result. Long chromosomes with proteins can need far more than 16 GB: a run on chromosome 2 of the fruit fly peaked at about 45 GB.

**Licences.** The app is under the MIT licence. It contains DIAMOND (GPL-3) and AUGUSTUS (Artistic-1.0); their source, with our changes, is in `tool-source-*.tar.xz`. The other licences are in the app.

---

진핵생물 게놈에서 유전자를 찾는 Windows 앱입니다. 터미널이 필요 없습니다. 64비트 Windows 10(버전 1903) 이상, 메모리 16 GB 이상이 필요합니다.

**설치.** `setup.exe`로 끝나는 파일을 내려받아 실행하세요. 관리자 권한은 필요 없습니다. 서명하지 않은 앱이라 브라우저가 위험하거나 흔하지 않은 파일이라며 저장을 막을 수 있습니다. PowerShell의 `Get-FileHash`로 나온 체크섬을 `SHA256SUMS.txt`와 비교해 같으면 브라우저의 다운로드 목록에서 유지를 고르고, 다르면 지우세요. 실행할 때도 같은 이유로 "Windows의 PC 보호" 화면이 나옵니다. **추가 정보**를 누른 다음 **실행**을 누르세요. 처음 시작할 때 약 3 GB를 내려받고, 디스크 공간이 약 8 GB 필요합니다.

**기능.** 게놈(FASTA)에서 유전자를 예측합니다. RNA-seq 리드를 넣으면 유전자를 바로잡고 더합니다. 리드가 인트론을 확인한 자리에서는 예측 모델의 점수보다 리드를 먼저 봅니다. 근연종의 단백질도 근거로 함께 쓸 수 있습니다. RNA-seq을 넣으면 시간이 훨씬 오래 걸립니다. AUGUSTUS를 예측 도구로 더 켤 수도 있습니다. AUGUSTUS는 그 게놈에서 확실한 유전자를 골라 배우며, 그런 유전자가 50개 이상 있어야 합니다. 되찾는 유전자보다 틀린 유전자가 더 많이 늘어 기본으로는 꺼져 있습니다. 요각류에서는 놓친 자리가 9%에서 4%로 줄었지만 exon F1이 82.7에서 77.6으로 떨어졌습니다.

**한계.** NVIDIA 그래픽 카드는 쓰지 않습니다. 첫 번째 예측 도구인 Tiberius에는 선충, 갑각류, 연체동물, 홍조류 등 많은 분류의 모델이 없습니다. 이런 생물은 Vipsania로 예측하고 원하면 AUGUSTUS를 더하며, RNA-seq 리드가 꼭 필요합니다. RNA-seq 없이 단백질만 넣으면 결과가 바뀌지 않습니다. 염색체가 긴 게놈에 단백질을 넣으면 메모리가 16 GB보다 훨씬 많이 필요할 수 있습니다. 초파리 2번 염색체 분석은 최대 약 45 GB를 썼습니다.

**라이선스.** 앱은 MIT 라이선스입니다. DIAMOND(GPL-3)와 AUGUSTUS(Artistic-1.0)가 들어 있고, 고친 내용을 포함한 소스는 `tool-source-*.tar.xz`에 있습니다. 다른 라이선스는 앱에서 볼 수 있습니다.
