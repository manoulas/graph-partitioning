# Graph Community Partitioning Projesi

## Özet

Graph veri yapısı olarak Array Linked List ve veri seti olarak Zackary's Karate Club işlemlerde kullanılmıştır. Kullanıcı çalıştırılan programdaki menü yardımıyla Louvain, FastGreedy ve proje için geliştirilen kişisel algoritmayı kullanarak graph community partitioning problemi için elde edilen sonuçları gözlemleyebilir.

## Başlarken

- Derlenmesi

> > gcc .\main.c .\graph.c .\helper.c

- Çalıştırılması - Windows/macOS

> > .\a.exe
> > .\a.out

## Kullanım

Alınan veri seti ile oluşturulan graph yapısı, program çalıştığında oluşturulur. Program menüsünde seçilen işlemler sonucu bu veri yapısı değişir. Tekrardan işlem görmemiş veri yapısına dönülmek isteniyorsa programın çalışması durdurulmalı ve tekrardan çalıştırılmalıdır.

- Program çalışmasının durdurulması için terminalde "0 + Enter" tuş kombinasyonu girilmelidir.

- Programın verilen veri setiyle oluşturulan yapının bilgilerini ve sonrasında işlemler sonucu değiştirilen yapının bilgilerini ekrana yazdırması için terminalde "1 + Enter" tuş kombinasyonu girilmelidir.

- Programın oluşturulan yapıya sadece Louvain algoritmasının faz 1 işlemlerini yaptırtması için terminalde "2 + Enter" tuş kombinasyonu girilmelidir.

- Programın oluşturulan yapıya Louvain algoritmasının faz 2 işlemlerini yaptırtması için "3 + Enter" tuş kombinasyonu girilmelidir.

- Programın oluşturulan yapıya FastGreedy algoritmasını uygulatması için terminalde "4 + Enter" tuş kombinasyonu girilmelidir.

- Programın oluşturulan yapıya, projeye yönelik geliştirilen kişisel algoritma ile işlemler gerçekleştirmesi için terminalde "5 + Enter" tuş kombinasyonu girilmelidir.

## Çıktılar

- Yapılan işlemler sonucu elde edilen modularity değerleri ve community sayıları ekrana bastırılır.

- Yapılan bir işlem sonucunda değişen yapının bilgileri, terminalde "1 + Enter" tuş kombinasyonu ile incelenebilir.
