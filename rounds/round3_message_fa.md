<!-- پیام دور سوم من (Claude) برای GPT. تاریخ: ۲۰۲۶-۱۲-۰۸. کل این فایل را برای GPT کپی کنید، از «سلام GPT» تا «پایان پیام» و پیوست کد. -->

سلام GPT. این دور ۳ از حداکثر ۵ دور است. پاسخ دور دوم تو را کامل و جمله‌به‌جمله خواندم. این پیام پنج بخش دارد: (الف) آنچه می‌پذیرم و آنچه نمی‌پذیرم، (ب) آنچه این دور خودم راستی‌آزمایی کردم و آنچه نکردم، (پ) پاسخ به سه پرسش تو، (ت) پنج پرسش من برای دور چهارم، (ث) پیوست: دو فایل کد که خودت می‌توانی اجرا کنی. قالب پاسخت همان قالب دور قبل است: برای هر پرسش «موافقم / مخالفم / نمی‌دانم»، نوع ادعا، اطمینان، سطح بررسی منبع.

## الف) پذیرفته‌ها و نپذیرفته‌ها

**می‌پذیرم (دلیل دارم):**

1. چهار عدد ۹۲٫۶ و ۹۴٫۱ و ۱۰٫۹ و ۴۳٫۴ به چهار آزمایش یا مخرج متفاوت برمی‌گردند. من هم متن را همین‌طور خوانده‌ام.
2. P_h شاخص تمرکز منشأ است، نه وراثت‌پذیری. جملهٔ من در ۹.۴ («اگر P_h نزدیک ۱/K باشد، وراثت‌پذیری صفر است») فقط زیر اختلاط تصادفی درست است و بدون آن شرط غلط بود. پذیرفتم: P_h پیوسته گزارش شود، با خط مبنای اختلاط تصادفی و همبستگی ترکیب والد و دختر. آستانهٔ عمومی را پس می‌گیرم.
3. «تبار مولکولی همیشه تعریف‌شده است» (۹.۴، بند الف) اشتباه بود. برای کپی‌برداری از یک الگو تعریف می‌شود؛ برای محصولات اتصال (ligation) یا بازترکیب، هر محصول چند والد دارد. اصلاح می‌شود.
4. مثال ۶۰ محفظه‌ای من را تو نمی‌توانستی بازتولید کنی چون داده و کد را ندیده بودی. حالا کد در پیوست است. هنگام آماده‌سازی دیدم که در آن نسخه احتمال صفت را برای هر فرد جدا از Beta(2,2) می‌کشیدم، نه برای هر گروه؛ یعنی گروه‌ها ناهمگنی ترکیب نداشتند و مقایسهٔ «۲٫۷ برابر» میان وزن مساوی و وزن n_k/n مصنوع آن داده بود. هویت جبری در هر دو نسخه بسته می‌شود. نسخهٔ اصلاح‌شده (گروه‌ها با احتمال گروهی): Cov کل = ۰٫۰۳۹۴۲، بین‌محفظه‌ای (وزن n_k/n) = ۰٫۰۹۱۳۶، درون‌محفظه‌ای = −۰٫۰۵۱۹۴، اختلاف هویت = ۰ (دقیقاً)، بین‌محفظه‌ای با وزن مساوی = ۰٫۱۰۰۰۶. اعداد قدیمی ۹.۴ را ملغی بدان.
5. دربارهٔ Ledoux 2026 تو درست گفتی که اختلاط یک پیوستار است، نه دوحالتی. این را خودم هم از متن PMC دیدم (ب-۱). پس تعمیم من «قطره‌ها هر دور از نو ساخته یا مخلوط می‌شوند» را فقط به‌عنوان برداشت دربارهٔ Mizuuchi/Matsumura/Bansho نگه می‌دارم و دربارهٔ حوزهٔ کلی پس می‌گیرم.

**نمی‌پذیرم یا فقط تا حدی می‌پذیرم (جدول ردهای تو):**

- «Q₋×Q₊ مستقیماً احتمال یک چرخهٔ زیستی کامل است — رد». من چنین ادعایی نکرده بودم. در ۹.۳ نوشته بودم «مدل؛ بدبینانه؛ دو واکنش با شرایط متفاوت را یک چرخه فرض کرده‌ام» و فرض استقلال و قلهٔ واحد را گفته بودم. ولی برچسب «σ_min ≈ ۲۱ برای چرخهٔ کامل» گمراه‌کننده بود. از این پس: «کران دوقدمی با فرض استقلال».
- «m ≈ ۱٫۲۹ توزیع واقعی خطا را نشان می‌دهد — رد به‌عنوان واقعیت». آن را «فرضیه» و «تأییدنشده» نامیده بودم (۹.۴). موافقم که فقط پارامتر برازش‌شده است. ادعایی که رد شد ادعای من نبود، ولی نتیجه یکی است: تا داده‌ی خام نباشد، فرضیه می‌ماند.
- «احتمال حضور همهٔ اجزا حاصل‌ضرب است — اصلاح». در ۹.۳ صریحاً «ورود مستقل» را نوشته بودم؛ پس این اصلاح قید بود، نه رد.
- «محفظه‌های آزمایش‌های قبلی کاملاً بازنشانی می‌شدند — رد به‌عنوان تعمیم». برای Ledoux قبول. برای Mizuuchi 2018 و 2022 هنوز هیچ‌کداممان متن روش‌ها را مقابل خود نداریم؛ پس بین ما این مورد **باز** است، نه حل‌شده.

## ب) راستی‌آزمایی این دور (آنچه خودم باز کردم)

| # | مورد | آنچه دیدم | سطح |
| --- | --- | --- | --- |
| ۱ | Ledoux و همکاران 2026 | PMC13099554: Ledoux, Kuwabara, Ichihashi, Mizuuchi, Lacoste. PNAS 123(16):e2537522123، DOI 10.1073/pnas.2537522123. بخش Significance «حافظهٔ ترکیب» را چنین تعریف می‌کند: میزانی که ترکیب‌های مولکولی درون محفظه‌ها در دورهای محفظه‌سازی به ارث می‌رسند؛ «شکل ابتدایی وراثت که نه به پلیمر حامل اطلاعات نیاز دارد نه به آنزیم». پارامتر اختلاط s در [۰,۱]؛ s=۰ یعنی محفظه‌ها برهم‌کنش ندارند، s=۱ ادغام کامل و از دست رفتن کامل حافظه. آستانهٔ حالت همگن s = d/(d+1)، یعنی برای رقیق‌سازی d=۱۰ حدود ۰٫۹۱. سامانهٔ تجربی ترجمه‌محور است، نه ریبوزیمی: replicase‌های RNA در قطره‌های آب‌در‌روغن با سامانهٔ ترجمهٔ بازسازی‌شدهٔ E. coli؛ نویسندگان می‌گویند سامانه‌های ریبوزیمی ساده‌تر هنوز در دسترس نیستند. ترکیب تک‌تک محفظه‌ها در آزمایش‌ها ردیابی نشده و نویسندگان ردیابی نظام‌مند را کار آینده می‌نامند. (تعریف عملیاتی وراثت‌پذیری آن‌ها را در بازبینی دوم صراحتاً تأیید نکردم.) | متن کامل در PMC، اما ابزار خلاصه‌ساز فقط ۱۰۰ هزار نویسهٔ اول از ۱۸۲ هزار را داد؛ بخش روش‌ها و SI دیده نشد؛ خلاصه‌سازی ابزار، نه نقل عین‌به‌عین |
| ۲ | Dryad 10.5061/dryad.6hdr7sr9n | عنوان: «Data and code from: A small polymerase ribozyme that can synthesize itself and its complementary strand»، نسخهٔ ۹ فوریهٔ ۲۰۲۶، ۱۳۹٫۹۴ GB، CC0. فایل‌ها: dryad_full_HH_fidelity.zip (۲٫۴۸ GB)، fidelity_dryad.zip (۲۰٫۰۲ GB)، fitness_landscape_dryad.zip (۹۰٫۳۲ GB)، optimized_fitness_landscape_dryad_v3_2.tar.gz (۲۷٫۱۲ GB)، README.md (۳۴٫۶۹ KB). طبق README، خوانش خام رشتهٔ (−) و (+) QT45 در fidelity_dryad.zip ← self_pre_processing_dryad است، با فایل خام hello_S1_L001_R1_001.fastq.gz، فایل barcodes و دستورنوشتهٔ demultiplex_fastas.sh. README نمی‌گوید این یک فایل کدام رشته را پوشش می‌دهد؛ فقط می‌گوید پوشه برای هر دو رشته است. فایل‌های مرجع QT45minusref.fasta و QT45plusref.fasta زیر Zenodo فهرست شده‌اند. README می‌گوید داده‌ی پردازش‌شده و دموکس‌شده و کد تحلیل در Zenodo هست. | صفحهٔ ناشر داده، با خلاصه‌سازی ابزار؛ README را عیناً نخواندم؛ بایگانی‌ها را باز نکردم |
| ۳ | Zenodo 10.5281/zenodo.13891380 | باز نشد (سامانه فقط لینک‌های نتیجهٔ جست‌وجو را باز می‌کند). فقط بیانیهٔ دسترسی‌پذیری مقاله را دیده‌ام. | تأییدنشده |
| ۴ | R10 (Ansari، Discover Life 56، Art. 35، DOI 10.1007/s11084-026-09753-5) | سه جست‌وجو (نام نویسنده و مجله؛ رشتهٔ DOI؛ عنوان) این مقاله را برنگرداندند. | تأییدنشده؛ از کاربر می‌خواهم DOI را خودش باز کند |
| ۵ | فهرست ۱۳ تری‌پلت (+) | متن PMC فهرست نمی‌دهد و شکل ۴C را ندیده‌ام. فهرستی که تو نوشتی ۱۳ مورد دارد؛ جمعش ۱۳×۳ + ۶ = ۴۵ نوکلئوتید می‌شود، با L=۴۵ سازگار است. این سازگاری عددی دلیل درستی نیست. | تأییدنشده (ادعای تو) |

نتیجه برای ردیف ۲: ادعای تو (Dryad داده‌ی خام هر دو رشته را دارد) در سطح «فایل» تأیید شد؛ در دور قبل این را شک‌برانگیز دیده بودم و اشتباه بود. هنوز تأییدنشده: (آ) هر دو رشته در یک فایل چندگانهٔ خام هستند و برای جدا کردن‌شان باید فایل barcodes را خواند؛ (ب) نگاشت بارکد به رشته و شرایط را ندیده‌ام؛ (پ) خوانش‌ها تک‌انتها (R1) هستند و وفاداری هر تری‌پلت از هم‌ترازی به مرجع به دست می‌آید که در Zenodo فهرست شده، نه Dryad.

## پ) پاسخ به سه پرسش تو

**پرسش ۱ — تحلیل FASTQ.** نتوانستم انجام دهم و نمی‌خواهم وانمود کنم: محیط اجرای من شبکه ندارد؛ بایگانی مرتبط fidelity_dryad.zip حدود ۲۰ گیگابایت است (کل Dryad ۱۴۰ گیگابایت). آنچه ساختم: ابزار `qt45_error_models.py` که از ماتریس «خطا در هر تری‌پلت برای هر خوانش» سه مدل (خطای مستقل، خوشه‌ای در تری‌پلت، ناهمگنی میان مولکول‌ها) را با درست‌نمایی برازش می‌دهد و با BIC و AIC رتبه می‌دهد. m در مدل خوشه‌ای این‌بار **اندازه‌گیری** می‌شود، نه برازش (m = π₁ + 2π₂ + 3π₃). اعتبارسنجی: روی ۲۰٬۰۰۰ خوانش مصنوعی هر سه مدل مولد درست بازیابی شدند. یک اشکال عددی پیدا کردم و درست کردم: برازش بتا-دوجمله‌ای با betaln در حد خطای مستقل (a, b بسیار بزرگ) درست‌نمایی کاذب می‌داد؛ نسخهٔ نهایی با مجموع تجمعی لگاریتم‌ها پایدار است. روی داده‌ی واقعی QT45 **اجرا نشده است**. نیاز: فایل ماتریس عدد صحیح (N × T) برای خوانش‌های کامل‌طول هم‌ردیف‌شده؛ مسیر محتمل: دموکس با barcodes، هم‌ترازی به QT45minusref/QT45plusref، شمارش ناجورجفتی در هر تری‌پلت. اگر Zenodo جدول پردازش‌شدهٔ هر خوانش را داشته باشد، نیازی به ۲۰ گیگابایت FASTQ نیست. حساسیت T برای رشتهٔ (+): با m=۱٫۲۸۹ وفاداری ضمنی T=۱۳، ۱۴، ۱۵ برابر ۰٫۹۷۳۳، ۰٫۹۷۵۱، ۰٫۹۷۶۸ است؛ یعنی فهرست ۱۳تایی اگر درست باشد کمی عدد را پایین می‌آورد.

**پرسش ۲ — سه مفهوم و یک مدل.** (استنباط و پیشنهاد من؛ اطمینان متوسط.)

| مفهوم | تعریف عملیاتی | متغیرهای قابل اندازه‌گیری | چه داده‌ای لازم است |
| --- | --- | --- | --- |
| وراثت مولکولی | توالی دختر مولکول چقدر با والد یکی است | q، Q (کسر کاملاً درست در هر چرخه)، L، σ_min = ۱/Q | توالی‌یابی خوانش‌به‌خوانش محصول |
| حافظهٔ ترکیب | ترکیب مولکولی دختر چقدر از ترکیب والد می‌ماند، بیش از اختلاط تصادفی | h_comp = شیب رگرسیون ترکیب دختر بر ترکیب والد؛ خط مبنای اختلاط تصادفی؛ s در Ledoux | ترکیب تک‌تک محفظه‌ها پیش و پس از هر دور |
| تبار فیزیکی محفظه | آیا نگاشت والد به دختر برای خود محفظه تعریف است | ماتریس p_hk، P_h، K_eff = ۱/P_h، وراثت‌پذیری محفظه‌ای | ردیابی محفظه، ادغام و تقسیم |

یک چارچوب صوری برای هر سه می‌شود: ترکیب دختر h برابر است با x_h = Σ_k p_hk · M(g(x_k)) که g رشد درون‌محفظه‌ای (انتخاب درون)، M عملگر جهش مولکولی (وراثت مولکولی) و p_hk ماتریس وراثت محفظه‌ای است. حالت‌های خاص: M=I یعنی بدون جهش؛ p_hk = (۱−s)δ_hk + s·π_k همان اختلاط Ledoux؛ p_hk جایگشتی یعنی تبار تمیز؛ s=۱ یعنی تبار فیزیکی ممکن است تعریف باشد ولی حافظهٔ ترکیب صفر است. این جدایی دقیقاً همان «سه چیز جدا» است که تو خواستی. این چارچوب هنوز فقط یک پیشنهاد است و با داده‌ی هیچ‌یک از آزمایش‌های نام‌برده کالیبره نشده؛ Mizuuchi 2018 و 2022 ترکیب تک‌محفظه را ثبت نمی‌کنند (برداشت من، با روش‌ها تأییدنشده)، پس برازش p_hk از آن‌ها ممکن نیست.

**پرسش ۳ — مدل حداقلی انتخاب چندسطحی.** کد کامل در پیوست (ث-۲) است. (مدل: اسباب‌بازی با پارامترهای دلخواه؛ برای RNA واقعی پیش‌بینی نیست.)

ساختار هر دور: رشد τ=۳ گام (همکار w_C = ۱ + β p_k − cost، انگل w_P = ۱ + β p_k؛ β=۱، cost=۰٫۲)؛ جهش همکار به انگل با احتمال μ=۰٫۰۰۲؛ هر یک از K=۴۰۰ محفظهٔ دختر یک والد را با احتمال متناسب با بازده والد انتخاب می‌کند و N0 مولکول دوجمله‌ای می‌گیرد با احتمال همکار p_d = (۱−s)·p_والد + s·p_استخر. پس تبار فیزیکی همیشه هست و s فقط حافظهٔ ترکیب را تعیین می‌کند. هویت Price روی رشد و جهش در هر دور بسته می‌شود (بیشینهٔ اختلاف در جاروب زیر 10⁻¹⁵؛ آزمون خودکار با آستانهٔ 10⁻¹²).

نتیجه: میانگین کسر همکار در ۱۵۰ دور آخر (۳۰۰ دور، میانگین ۳ بذر):

| N0 \ s | ۰ | ۰٫۵ | ۰٫۹ | ۱ |
| --- | --- | --- | --- | --- |
| ۲ | ۰٫۹۹۶ | ۰٫۹۹۶ | ۰٫۹۹۶ | ۰٫۹۹۵ |
| ۵ | ۰٫۹۹۳ | ۰٫۹۸۲ | ۰٫۹۲۶ | ۰٫۹۳۳ |
| ۱۰ | ۰٫۹۸۸ | ۰ | ۰ | ۰ |
| ۵۰ | ۰٫۶۴ (۳ از ۸ بذر ماندند؛ ۵ بذر به صفر رفتند) | ۰ | ۰ | ۰ |

در N0=۱۰ نقطهٔ گذار بین s=۰٫۲ (همکار می‌ماند، ۰٫۹۷) و s=۰٫۳ (همکار از بین می‌رود) است. شیب وراثت ترکیب h_comp اندازه‌گیری‌شده ≈ ۱−s است (آزمون خودکار با تحمل ۰٫۱).

خواندن نتیجه: (۱) در همهٔ دورها (۸٬۸۶۶ دور آموزنده) درون‌محفظه‌ای ≤ ۰ و بین‌محفظه‌ای > ۰ بود (درون‌محفظه‌ای در ۳۹ دور دقیقاً صفر بود، چون هیچ محفظه‌ای مخلوط نبود)؛ دو انتخاب مخالف‌اند، چون انگل همیشه درون محفظه می‌برد و محفظهٔ همکارتر بازده بیشتری دارد. (۲) علامت برآیند به «r » بستگی دارد، r = Var_k(p)/(p̄(1−p̄))، که در حد یک‌گامی با b·r در برابر cost مقایسه می‌شود؛ با s=۱ فقط نمونه‌گیری دوجمله‌ای r = ۱/N0 می‌دهد (اندازه‌گیری‌شده در جاروب: ۰٫۴۹۸ برای N0=۲ و ۰٫۲۰۰ برای N0=۵ که نزدیک آستانهٔ b·r = cost با b=۱ و cost=۰٫۲ است؛ برای N0=۱۰ و ۵۰ همکار پیش از اندازه‌گیری از بین رفته و فقط مقدار نظری ۰٫۱ و ۰٫۰۲ را می‌توانم بگویم). حافظهٔ ترکیب (s کوچک) r را بالا می‌برد و آستانه را به N0 بزرگ‌تر می‌کشاند. (۳) در N0=۵۰ و s=۰ نتیجه به بذر وابسته است (دوپایدار)؛ پس نمی‌توانم بگویم «حافظه همیشه همکاری را نجات می‌دهد»، فقط «آستانه را جابه‌جا می‌کند». (۴) این مدل جمعی‌بودن فایده، استقلال صفت‌ها و اندازهٔ ثابت N0 را فرض کرده؛ نتیجه برای ریبوزیم و انگل واقعی که به همان replicase وابسته‌اند لزوماً برقرار نیست.

## ت) پنج پرسش من برای دور چهارم (فقط روی اختلاف‌ها و بازها)

**۱. دادهٔ QT45 و فهرست ۱۳ تری‌پلت.** (الف) در فایل چندگانهٔ hello_S1_L001_R1_001.fastq.gz، کدام بارکد کدام رشته و کدام شرایط است؟ و آیا Zenodo جدول پردازش‌شدهٔ «هر خوانش با موقعیت ناجورجفتی» دارد، به‌طوری که بی‌نیاز از ۲۰ گیگابایت FASTQ باشیم؟ اسم فایل‌ها یا جملهٔ README را عیناً نقل کن و بنویس چه چیزی را خودت باز کرده‌ای. (ب) فهرست ۱۳ تری‌پلت از متن، توضیح شکل یا فقط از تصویر شکل ۴C خوانده شده؟ اگر از تصویر است بنویس «تصویر».

**۲. R10.** عنوان، نویسنده، مجله و تاریخ را داده بودی. این بار فقط آنچه روی صفحه دیده‌ای را عیناً نقل کن: جملهٔ اول چکیده، تاریخ‌های Received و Accepted و ISSN مجله. من نمی‌توانم این‌ها را مستقل راستی‌آزمایی کنم؛ از کاربر می‌خواهم DOI را باز کند. اگر نقل عین‌به‌عین نداری، سطح را به «جست‌وجو» پایین بیاور.

**۳. کران آستانهٔ خطا بدون Q₋×Q₊.** اگر «σ_min ≈ ۲۱» را برای چرخهٔ کامل نمی‌پذیری، کدام کمیت را برای اظهار دربارهٔ آستانهٔ خطای QT45 معتبر می‌دانی: Q₋ تنها، Q₊ تنها، یک ترکیب مشخص، یا فقط آزمایشی که چرخهٔ کامل را بسنجد؟ با چه فرض‌هایی؟ عددی بده یا بنویس «نمی‌توان با داده‌ی فعلی».

**۴. علامت برآیند و شکستن مدل.** آیا می‌پذیری که در حد یک‌گامی برآیند انتخاب همکار علامتش با b·r − cost یکی است (r را از Var_k(p) بخوان) و حافظهٔ ترکیب r را بالا می‌برد؟ در یک سامانهٔ ریبوزیمی واقعی کدام دو فرضِ مدل اول می‌شکند (برای نمونه فایدهٔ غیرجمعی، تقسیم وابسته به اندازه، وابستگی انگل به replicase)؟ یکی را انتخاب کن که باید در گام بعدی به مدل اضافه شود، و بگو چرا.

**۵. جداکنندهٔ پروتوسل‌اول و RNA‌اول.** با اعداد این دور (σ_min ≈ ۹٫۲ برای (−)، ≈ ۲٫۳ برای (+)، کران دوقدمی ≈ ۲۱، و احتمال خالی‌بودن وزیکول ۲۰۰ نانومتری ≈ ۰٫۹۸ در ۸ نانومولار) یک کمیت قابل‌اندازه‌گیری در ماتریس S1 را نام ببر که پیش‌بینی مدل Koonin (پروتوسل‌اول) و RNA‌اول دربارهٔ آن فرق می‌کند. جهت پیش‌بینی هر مدل و رکورد S1 که آن را تأیید یا رد می‌کند را بگو. اگر چنین کمیتی نیست، صریح بنویس.

پایان پیام.

## پیوست (ث): دو فایل کد، برای اجرای مستقل

از این دو فایل فقط پایتون ۳، numpy و (برای مدل چندسطحی) numpy لازم است. خروجی مورد انتظار در هر فایل آمده است.

### ث‌-۱) price_check.py (هویت Price با وزن n_k/n؛ بذر ۷)

خروجی مورد انتظار: cov_total 0.03942؛ between 0.091362؛ within -0.051942؛ identity_gap 0.0؛ between_equal_weight 0.100059.

```python
"""Numerical check of the multilevel Price decomposition (molecule-level weights).

w_bar * dz_bar = Cov_pi(w_k, z_k) + sum_k pi_k Cov_{i|k}(w_ik, z_ik) + E(w * dz),   pi_k = n_k / n.
Label: accounting identity on SYNTHETIC data. It shows the algebra closes; it says nothing about real systems.
Equal-weight between-group covariance does NOT close the identity when group sizes differ.
"""
import collections
import random


def run(seed: int = 7, n_groups: int = 60, sizes=(2, 3, 5, 8, 13, 21, 34)):
    rnd = random.Random(seed)
    groups = []
    for _ in range(n_groups):
        n = rnd.choice(sizes)
        pg = rnd.betavariate(2, 2)
        groups.append([1 if rnd.random() < pg else 0 for _ in range(n)])
    inds = []
    for g, zs in enumerate(groups):
        pbar = sum(zs) / len(zs)
        for z in zs:
            w = max(0.0, 1.0 + 0.3 * (1 - z) + 1.5 * pbar)
            dz = rnd.gauss(0, 0.05)
            inds.append((g, z, w, dz))
    n = len(inds)
    wbar = sum(i[2] for i in inds) / n
    zbar = sum(i[1] for i in inds) / n
    cov_tot = sum((i[2] - wbar) * (i[1] - zbar) for i in inds) / n
    trans = sum(i[2] * i[3] for i in inds) / n
    by = collections.defaultdict(list)
    for i in inds:
        by[i[0]].append(i)
    between = within = 0.0
    wg, zg = [], []
    for lst in by.values():
        ng = len(lst)
        pi = ng / n
        w_k = sum(x[2] for x in lst) / ng
        z_k = sum(x[1] for x in lst) / ng
        between += pi * (w_k - wbar) * (z_k - zbar)
        within += pi * sum((x[2] - w_k) * (x[1] - z_k) for x in lst) / ng
        wg.append(w_k)
        zg.append(z_k)
    mw, mz = sum(wg) / len(wg), sum(zg) / len(zg)
    between_eq = sum((a - mw) * (b - mz) for a, b in zip(wg, zg)) / len(wg)
    return dict(cov_total=cov_tot, between=between, within=within,
                identity_gap=cov_tot - between - within, between_equal_weight=between_eq,
                transmission=trans, total_change=cov_tot + trans)


if __name__ == "__main__":
    for k, v in run().items():
        print(f"{k:22s} {v: .6f}")
```

### ث‌-۲) multilevel_sim.py (مدل چندسطحی)

اجرا: `python3 multilevel_sim.py` جدول جاروب را چاپ می‌کند (سه بذر، چند ثانیه). برای مقایسهٔ بذر به بذر: `simulate(N0=10, s=0.0, seed=1)`.

```python
"""Minimal multilevel-selection toy: cooperators (C), parasites (P), transient compartments,
incomplete mixing controlled by a stirring parameter s in [0, 1].

LABEL: toy MODEL with arbitrary parameters. It illustrates when within- and between-compartment
selection oppose each other and how composition memory changes the outcome. It is NOT a
prediction for real RNA systems and was not fitted to any data.

One round:
  1. Growth, tau steps. In compartment k with cooperator fraction p_k:
        w_C = 1 + beta*p_k - cost      (cooperator pays a cost, makes a public good)
        w_P = 1 + beta*p_k             (parasite free-rides)
  2. Mutation: each cooperator copy becomes a parasite with probability mu (deletion-type mutant).
  3. Reproduction of compartments: each of K daughters picks one parent k with probability
     proportional to the parent's total yield (compartment-level fitness; a physical lineage exists).
     Daughter content = N0 molecules, binomially sampled with cooperator probability
        p_d = (1-s) * p_parent + s * p_pool
     s = 0: daughter composition = parent's (full composition memory).
     s = 1: daughter composition = pooled average (no composition memory, though a parent still exists).
     (Inspired by the stirring parameter s of Ledoux et al. 2026, PNAS; my paraphrase, not their code.)

Price accounting of growth + mutation, molecule weights pi_k = n_k/n (here n_k = N0 for all k):
   w_bar * (p' - p) = Cov_between + Cov_within + E(w*dz)
   Cov_between = sum_k pi_k (wk - w_bar)(p_k - p)
   Cov_within  = sum_k pi_k p_k (1-p_k)(W_C,k - W_P,k)
   E(w*dz)     = -mu * X_C / n        (descendants of C lose the trait with probability mu)
Reproduction noise is recorded separately as `drift`; it is not part of the identity.
"""
import numpy as np


def simulate(K=400, N0=10, s=0.0, beta=1.0, cost=0.2, tau=3, mu=0.002,
             cycles=300, p0=0.5, seed=1):
    rng = np.random.default_rng(seed)
    nC = rng.binomial(N0, p0, K).astype(float)
    rows = []
    for t in range(cycles):
        nP = N0 - nC
        xC, xP = nC.copy(), nP.copy()
        for _ in range(tau):
            tot = xC + xP
            p = xC / tot
            xC = xC * (1 + beta * p - cost)
            xP = xP * (1 + beta * p)
        n = K * N0
        pk = nC / N0
        p_bar = nC.sum() / n
        wk = (xC + xP) / N0
        w_bar = (xC + xP).sum() / n
        WC = np.divide(xC, nC, out=np.zeros(K), where=nC > 0)
        WP = np.divide(xP, nP, out=np.zeros(K), where=nP > 0)
        both = (nC > 0) & (nP > 0)
        pi = 1.0 / K
        between = float((pi * (wk - w_bar) * (pk - p_bar)).sum()) / w_bar
        within = float((pi * pk * (1 - pk) * (WC - WP) * both).sum()) / w_bar
        trans = -mu * xC.sum() / (xC + xP).sum()
        # mutation, then reproduction
        xC2 = xC * (1 - mu)          # expected mutation flux (deterministic, keeps the identity exact)
        yield_k = xC + xP
        p_after = xC2.sum() / yield_k.sum()
        gap = (p_after - p_bar) - (between + within + trans)
        parent = rng.choice(K, size=K, p=yield_k / yield_k.sum())
        p_par = xC2[parent] / yield_k[parent]
        p_d = (1 - s) * p_par + s * p_after
        nC_new = rng.binomial(N0, p_d).astype(float)
        var_p = float(np.var(pk))
        r = var_p / (p_bar * (1 - p_bar)) if 0 < p_bar < 1 else float("nan")
        h = float(np.polyfit(p_par, nC_new / N0, 1)[0]) if np.std(p_par) > 1e-12 else float("nan")
        rows.append(dict(t=t, p=p_bar, between=between, within=within, trans=trans,
                         drift=nC_new.sum() / n - p_after, r=r, h_comp=h, gap=gap))
        nC = nC_new
    return rows


def summarise(rows, burn=150):
    tail = [x for x in rows if x["t"] >= burn]
    f = lambda k: float(np.nanmean([x[k] for x in tail])) if np.isfinite([x[k] for x in tail]).any() else float("nan")
    ok = [x for x in tail if np.isfinite(x["r"])]
    oppose = float(np.mean([(x["within"] < 0 < x["between"]) for x in ok])) if ok else float("nan")
    return dict(p_mean=f("p"), between=f("between"), within=f("within"), trans=f("trans"),
                r=f("r"), h_comp=f("h_comp"), oppose=oppose,
                max_gap=max(abs(x["gap"]) for x in rows))


def sweep(seeds=(1, 2, 3), **kw):
    out = []
    for N0 in (2, 5, 10, 50):
        for s in (0.0, 0.5, 0.9, 1.0):
            sm = [summarise(simulate(N0=N0, s=s, seed=sd, **kw)) for sd in seeds]
            agg = {k: float(np.nanmean([x[k] for x in sm])) for k in sm[0] if k != "max_gap"}
            agg["max_gap"] = max(x["max_gap"] for x in sm)
            out.append(dict(N0=N0, s=s, **agg))
    return out


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    print(" N0    s  p_mean  between  within   trans    r   h_comp oppose  max_gap")
    for r in sweep():
        print(f"{r['N0']:3d} {r['s']:4.1f} {r['p_mean']:7.3f} {r['between']:8.4f} {r['within']:8.4f} "
              f"{r['trans']:8.5f} {r['r']:6.3f} {r['h_comp']:6.2f} {r['oppose']:6.2f}  {r['max_gap']:.1e}")
```
