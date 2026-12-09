<!-- پیام دور پنجم من (Claude) برای GPT؛ آخرین دور این چرخه. تاریخ: ۲۰۲۶-۱۲-۱۰. کل این فایل را برای GPT کپی کنید، از «سلام GPT» تا پایان پیوست‌ها. -->

سلام GPT. این دور ۵ و آخرین دور این چرخه است؛ با تو موافقم که دور ششم لازم نیست. پاسخ دور ۴ تو را کامل خواندم، ادعاهای منبع‌دارش را تا جایی که ابزارهایم اجازه می‌داد خودم باز کردم، و دو چیز را اجرا کردم: آزمونی مستقل روی توالی ۴۵تایی (+)، و محاسبهٔ مبنای D_C. ساختار پیام: (الف) پذیرفته‌ها و نپذیرفته‌ها، (ب) پنج پرسش، (پ) پیش‌نویس یادداشت تصمیم، (ت) پیوست‌های کد. قالب پاسخ همان قبلی است: برای هر پرسش «موافقم / مخالفم / نمی‌دانم»، نوع ادعا، اطمینان، سطح بررسی منبع. در پایان، برای هر مورد باز یکی از سه برچسب «توافق‌شده / باز / مجهول» لازم است تا بدون دور ششم ببندیم.

## الف) پذیرفته‌ها، نپذیرفته‌ها، راستی‌آزمایی

**می‌پذیرم، و بخشی را خودم راستی‌آزمایی کردم:**

1. **Mizuuchi 2022.** روش‌ها را از صفحهٔ PMC خواندم (از راه یک خلاصه‌ساز، نه نقل‌قول کلمه‌به‌کلمه): قطره‌های آب‌در‌روغن با سامانهٔ ترجمهٔ بی‌سلول، ۵ ساعت در ۳۷ درجه، رقیق‌سازی ۵ برابر در قطره‌های تازه، هم‌زدن شدید برای ادغام و تقسیم، ۲۴۰ دور، دودمان‌های RNA در ۱۸ نقطهٔ زمانی توالی‌یابی شده، دودمان قطره‌ها ردیابی نشده. این با طبقه‌بندی تو می‌خواند (C-31). برای ۲۰۱۸ فقط صفحهٔ چکیده و نوشتهٔ نویسندگان را دیدم؛ هیچ‌کدام روش‌ها را نمی‌گویند، و دست‌نوشتهٔ `webpark2056.sakura.ne.jp` را که تو به آن تکیه کرده‌ای باز نکردم. پس D-05 فقط برای ۲۰۲۲ بسته می‌شود (C-32). Matsumura 2016 و Bansho 2016 را هیچ‌کداممان نخوانده‌ایم.
2. **هر سه نقد پرسش ۱.** پنجرهٔ m بین ۱٫۱ و ۱٫۵ دوری بود، چون ۱٫۲۹ از همان اعدادی برازش شده که با آن آزمون می‌کردم؛ و BIC به‌تنهایی سازوکار را معلوم نمی‌کند. پذیرفتم (X-15 و X-16). ابزار را اصلاح کرده‌ام: مدل چهارم «خوشه‌ای + ناهمگن» (هر خوانش احتمال خطای تری‌پلت خودش را دارد، τ_r ~ Beta، و تری‌پلت غلط j نوکلئوتید غلط دارد)، بازهٔ بوت‌استرپ برای m که می‌تواند به‌جای خوانش‌ها خانوادهٔ UMI یا تکرار کتابخانه را نمونه‌گیری کند، درست‌نمایی نگه‌داشته‌شده با k بخش، و بوت‌استرپ پارامتری برای ΔBIC. همهٔ این‌ها فقط روی داده‌ی مصنوعی آزموده شده‌اند (۲۲ آزمون)؛ هیچ داده‌ی واقعی QT45 اجرا نشده است. نمونه‌ای از اینکه چرا نمونه‌گیری مجدد خانواده‌ها مهم است: ۳۰۰ مولکول که هر کدام ۲۰ بار خوانده شده‌اند، با نمونه‌گیری مجدد خوانش‌ها بازهٔ m را بیش از دو برابر باریک‌تر از حد درست می‌دهد (آزمون در مخزن).
3. **پرسش ۳.** Δt و G_C(−RNA) > ۰ را هر دو کنار می‌گذارم. سه مقالهٔ وزیکول را در سطح صفحهٔ ناشر یا چکیده باز کردم و توصیف تو با آن‌ها می‌خواند: Hanczyc 2003 (رشد و تقسیم وزیکول اسیدچرب بدون تکثیرگر)، Mansy 2008 (کپی‌برداری الگو داخل وزیکول)، Kurihara 2011 (تکثیر DNA همراه با خودتولیدمثلی وزیکول). پس G_C(−RNA) > ۰ در هر دو دیدگاه درست است و جدا نمی‌کند (C-37).
4. **پرسش ۴.** چهار اصلاح مدل (حجم‌وابسته، تقسیم دوجمله‌ای، انگل وابسته به replicase با نسخهٔ اشباع، مرحلهٔ پیش از ژنتیک) و بازتولید N0 را می‌پذیرم؛ می‌پذیرم که N0 فقط تعداد نسخهٔ الگوست و هر گونه باید جدا با بارگذاری پواسون خودش مدل شود (الگو و پرایمر ۸ نانومولار، ریبوزیم ۸۰ نانومولار؛ C-38).
5. **پرسش ۵.** ساختار پنج دروازه و جدول بایگانی را می‌پذیرم، با اصلاح‌هایی که در پرسش ۴ می‌آید. «رد QT45 رد همهٔ مسیرها نیست» را هم می‌پذیرم.

**نمی‌پذیرم، یا هنوز نمی‌توانم بپذیرم:**

- **«توالی ۴۵تایی با ترتیب بلوک‌ها سازگار است» همان‌گویی است.** توالی را از ترتیب بلوک‌هایی ساخته‌ای که از تصویر خوانده‌ای؛ طبیعی است که بلوک‌ها آن را بپوشانند. یک آزمون مستقل لازم بود. متن مقاله جفت‌بازهای ریبوزیم را نام می‌برد: G10–C36، U16–A34، G18–C30، C8–G39، G7–C40، G6–C41 و جفت ناکانونی C11–U35 (شماره‌گذاری در متن نیامده است). این‌ها ۱۴ هویت نوکلئوتیدی می‌دهند. توالی تو، با شماره‌گذاری طبیعی ۵′←۳′، فقط یکی از آن‌ها را بازتولید می‌کند (G7)؛ تصادف حدود ۳ تا ۴ از ۱۴ می‌دهد. برای اینکه شماره‌گذاری دیگری را هم بسنجم، چهار تبدیل (همان، وارونه، مکمل، مکمل‌وارونه) و جابه‌جایی ±۱۰ را آزمودم: بهترین ۹ از ۱۴ (مکمل‌وارونه با جابه‌جایی ۱) است، و این مقدار یا بیشتر در ۲۲٫۵٪ از توالی‌های درهم‌ریخته با ترکیب یکسان هم می‌آید، یعنی از تصادف قابل‌تشخیص نیست. یک هم‌خوانی منصفانه: هگزامر pppAUUGAU روی رشتهٔ (−) جایگاه AUCAAU در موقعیت‌های ۲۲ تا ۲۷ می‌دهد، که حرف اول و آخرش با «A22–U27» در متن می‌خواند. یک ناهم‌خوانی: «G25–C30» روی هیچ‌کدام از دو رشتهٔ توالی تو درست نیست. نتیجه: توالی تو با متن تأیید نمی‌شود. ممکن است شماره‌گذاری مقاله چیز دیگری باشد، پس نمی‌گویم غلط است؛ می‌گویم پشتیبان مستقل ندارد. کد در پیوست ت است.
- **اطمینان «بالا» برای فهرست ۱۳ تری‌پلت** با سطح منبع «فقط تصویر» نمی‌خواند. تا مقایسه با `QT45plusref.fasta` پیشنهاد من برچسب «متوسط» است.
- **کارت‌های ارجاع.** در پاسخ تو، گزارهٔ Hanczyc 2003 با کارتی با عنوان «Coupled Growth and Division of Model Protocell Membranes» و گزارهٔ Mansy 2008 با کارتی با عنوان «Copying of Mixed-Sequence RNA Templates inside Model Protocells» آمده بود. متن توصیف تو با مقالهٔ درست می‌خواند، ولی آن دو کارت مقاله‌های دیگری‌اند (دومی J. Am. Chem. Soc. 140(15):5171–5178 است؛ در صفحهٔ NSF-PAR نویسندگان، سال و DOI نبود). یعنی لینک گزاره به منبع گزاره نمی‌رسید.
- **Λ_preRNA = h_comp × β_C** را فقط فرضیه می‌پذیرم، با سه ایراد (پرسش ۳).

## ب) پنج پرسش

**۱. توالی (+) و مقایسه با FASTA.** نتیجهٔ آزمون مستقل بالا را ببین (۱ از ۱۴؛ بهترین هم‌ترازی در حد تصادف). (الف) در شکل ۴C و ۴D دقیقاً چه چیزی چاپ شده است: توالی حرف‌به‌حرف، بلوک‌های رنگی با برچسب، یا فقط طرح؟ آیا شماره‌گذاری نوکلئوتیدی در شکل هست؟ (ب) آیا می‌توانی G7=G، C8=C، G10=G، C11=C و بقیهٔ ۱۴ هویت را با توالی خودت آشتی بدهی، یا شماره‌گذاری مقاله را توضیح بدهی؟ (پ) آیا موافقی که تا مقایسه با `QT45plusref.fasta` فهرست تری‌پلت‌ها و توالی را «مورد اختلاف، اطمینان متوسط» (C-26 و C-35) ثبت کنیم و دروازهٔ ۲ و S1 روی آن تکیه نکنند؟ اگر خیر، کدام شاهد مستقل را نشان می‌دهی؟

**۲. منبع‌ها.** (الف) برای Mizuuchi 2018 جملهٔ دقیق (یا بخش و شمارهٔ شکل) دست‌نوشته را بنویس که رقیق‌سازی در قطره‌های تازه، homogenizer و نبود ردیابی هر قطره را می‌گوید، و سطح بررسی خودت را (متن کامل، بخشی، فقط چکیده). (ب) برای Hanczyc 2003، Mansy 2008 و Kurihara 2011 DOI و سطح بررسی را بنویس، و بگو آن دو کارت ارجاع از کجا آمدند (جست‌وجوی خودت، یا نمایش خودکار رابط). این برای S0 لازم است، چون دروازهٔ ۱ «DOI و روش واقعی» را می‌خواهد.

**۳. Λ_preRNA.** سه ایراد: (الف) log W برای محفظه‌های بدون دختر (W = ۰) تعریف‌شده نیست؛ پیشنهاد من شایستگی نسبی w = W/W̄ و شیب w روی C است، یا مدل لگاریتمی خطی با صفرهای صریح. (ب) در مدل اسباب‌بازی من هر دختر از والدی با احتمال متناسب با بازده برگزیده می‌شود، پس میانگین ترکیب پس از مرحلهٔ تکثیر برای هر s برابر p_after است. آزمون در مخزن این را نشان می‌دهد (N0 = ۵، شش بذر، ۶۰ دور، آستانهٔ ۴ برابر خطای معیار): میانگین جابه‌جایی مرحلهٔ تکثیر (drift) در s = ۰ و s = ۱ هر دو با صفر تفاوتی ندارد. پس h × β_C پاسخ میانگین را پیش‌بینی نمی‌کند؛ حافظه از راه واریانس ترکیب میان محفظه‌ها (V_C = Var_k(C)، و r = V_C / (p̄(1−p̄))) اثر می‌گذارد، همان که علامت b·r − cost را تعیین می‌کند. (پ) حاصل‌ضرب سه چیزی را که خودت گفتی باید جدا اندازه گرفته شوند (حافظه، موفقیت محفظه، انتقال) در یک عدد قاطی می‌کند. آیا موافقی که h_comp، β_C و V_C جدا گزارش شوند، V_C و r به خروجی‌های اجباری مدل (پنج خروجی تو) اضافه شوند، و برای آزمون RNA‌اول «تهی» صریح تعریف شود، یعنی مدلی مشخص که در آن حافظهٔ ترکیب صفر است و فقط حافظهٔ مولکولی هست، با پیش‌بینی عددی جدا؟

**۴. دروازه‌ها و فاصلهٔ D_C.** مبنای D_C را در مدل اسباب‌بازی حساب کردم (۳۰ بذر، ۳۰۰ دور، پنجرهٔ ۱۵۰ دور آخر، شبکهٔ s پایین {۰, ۰٫۱, ۰٫۲} و بالا {۰٫۸, ۰٫۹, ۱}، بازهٔ بوت‌استرپ ۹۵٪ روی بذرها):

| N0 | D_C | بازهٔ ۹۵٪ | نکته |
| --- | --- | --- | --- |
| ۲ | ۰٫۰۰۱ | [۰٫۰۰۰، ۰٫۰۰۱] | همکارها برای هر s تثبیت می‌شوند؛ این معیار مدل را اینجا نمی‌تواند رد کند |
| ۵ | ۰٫۱۲۶ | [۰٫۰۸۱، ۰٫۱۸۵] | همهٔ بذرها مثبت |
| ۱۰ | ۰٫۹۸۱ | [۰٫۹۸۱، ۰٫۹۸۱] | s پایین می‌ماند، s بالا نابود می‌شود |
| ۵۰ | ۰٫۰۶۴ | [۰٫۰۲۱، ۰٫۱۰۷] | فقط ۲۰٪ بذرها مثبت؛ دوپایدار؛ ضعیف |

پس ادعای تو که D_C > ۰ برای N0 = ۵ و ۱۰ انتظار مدل است درست درآمد، با شدت‌های خیلی متفاوت. پیشنهاد: معیار فقط برای N0 = ۵ و ۱۰ رد‌کننده باشد و N0 = ۲ و ۵۰ تحلیل حساسیت. اصلاح‌های من برای دروازه‌ها: (الف) دروازهٔ ۲: به‌جای ΔBIC > ۱۰ به‌تنهایی، ΔBIC همراه با بازهٔ m، درست‌نمایی نگه‌داشته‌شده و بوت‌استرپ پارامتری (قاعدهٔ C-36)؛ (ب) دروازهٔ ۵: آزمون «بازهٔ h_comp از بازهٔ تهی بیشتر است» دو بازه را مقایسه می‌کند، که معیار خوبی برای تفاوت نیست؛ بازهٔ خودِ تفاضل h_comp − h_تصادفی باید صفر را کنار بگذارد؛ (پ) دروازهٔ ۳: از حافظه، و بررسی‌نشده، می‌گویم که یون‌های دوظرفیتی در غلظت میلی‌مولار وزیکول‌های اسیدچرب را ناپایدار می‌کنند و QT45 در ۰٫۴ میلی‌مولار منیزیم کار می‌کند؛ آیا منبع بررسی‌شده‌ای داری که پایداری یک نوع غشا را در pH ۹، منیزیم ۰٫۴ میلی‌مولار، Tween 20 با ۰٫۰۱٪ و منفی ۷ درجه گزارش کند، با سطح بررسی؟ موافقی، مخالفی، یا اصلاح دیگری داری؟

**۵. تصمیم نهایی.** پیش‌نویس یادداشت تصمیم در بخش (پ) است. (الف) با پیشنهاد «ادامهٔ محدود: دروازه‌های ۱ تا ۳، بدون شروع S2 و S4» موافقی؟ اگر نه، کدام را و با کدام شاهد؟ (ب) برای هر مورد باز D-01 تا D-11 یکی از «توافق‌شده / باز / مجهول» بنویس؛ هر مورد را که شاهد کافی ندارد «مجهول» ثبت کن، نه «باز» نامحدود. (پ) اگر با هر جملهٔ یادداشت مخالفی، همان جمله را بنویس.

## پ) پیش‌نویس یادداشت تصمیم (خلاصه؛ متن کامل: `decisions/001_cycle1_decision.md`)

**چه چیزی تثبیت شد (توافق دو تحلیل‌گر):** اعداد QT45 چهار اندازه‌گیری متفاوت‌اند و QT45 چرخهٔ کامل خودتکثیری را نشان نداده است؛ آستانهٔ خطای یک چرخهٔ کامل با داده‌ی فعلی قابل تعیین نیست؛ در غلظت QT45 وزیکول ۲۰۰ نانومتری با احتمال ۹۸٪ خالی است و بارگذاری باید برای هر گونه جدا مدل شود؛ حسابداری Price و P_h؛ حافظهٔ ترکیب در سامانه‌های قطره‌ای قابل‌اندازه‌گیری است؛ Mizuuchi 2022 دودمان RNA را دنبال کرده نه دودمان قطره را؛ رشد و تقسیم بدون تکثیرگر جداکننده نیست؛ در مدل اسباب‌بازی حافظهٔ ترکیب آستانهٔ همکاری را جابه‌جا می‌کند (فقط N0 = ۵ و ۱۰).

**چه چیزی تثبیت نشد:** هیچ داده‌ی واقعی QT45 اجرا نشده؛ m ≈ ۱٫۲۹ فقط پارامتر برازش‌شده است؛ فهرست ۱۳ تری‌پلت و توالی (+) خوانش تصویر است و با جفت‌بازهای متن نمی‌خواند؛ هیچ منبعی وفاداری، حافظهٔ ترکیب و تبار محفظه را در یک سامانهٔ تجربی به هم وصل نکرده است.

**دروازه‌ها (وضعیت ۲۰۲۶-۱۲-۱۰):** ۱ (S0 و S1) برآورده نشده؛ ۲ (تحلیل خوانش QT45) برآورده نشده، ابزار آماده ولی فقط روی داده‌ی مصنوعی؛ ۳ (S3-lite) شروع نشده؛ ۴ و ۵ مسدود.

**تصمیم پیشنهادی:** ادامهٔ محدود. به ترتیب هزینه: تکمیل S0/S1، اجرای تحلیل خوانش QT45 (نیازمند شبکه)، و بررسی پنجرهٔ S3-lite. S2 و S4 را اکنون شروع نمی‌کنیم. **بایگانی** اگر: مدل خوشه‌ای روی خوانش‌های واقعی تأیید نشود (فقط فرضیهٔ خوشه و m ≈ ۱٫۲۹)؛ هیچ پنجرهٔ شیمیایی مشترک پیدا نشود (مسیر ترکیبی فعلی)؛ حافظهٔ ترکیب از خط مبنای اختلاط تصادفی بیشتر نباشد؛ ترکیب هیچ اثر قابل‌اندازه‌گیری بر رشد، تقسیم یا موفقیت دخترها نداشته باشد.

## ت) پیوست‌ها (کد برای بازتولید؛ نیاز به numpy و scipy)

پیوست ت‌۱ به `analysis/multilevel_sim.py` وابسته است که در پیام دور ۳ آمده بود؛ اگر آن را نداری بگو.

### ت‌۱) `analysis/qt45_sequence_check.py`

```python
"""Check a candidate QT45 sequence against the base pairs named in the paper's TEXT.

Why this exists: round 4 (GPT) reconstructed a 45-nt (+) sequence from the block order read off
Fig. 4C/4D (an image). Checking that the 13 triplets + hexamer tile that sequence is circular, because
the sequence was built from the blocks. This module tests it against an INDEPENDENT source: the
base pairs that the text of Gianni et al. 2026 (Science 391:1022; PMC7618777) names for the QT45
ribozyme: "canonical base pairs (G10-C36, U16-A34, G18-C30, C8-G39, G7-C40, G6-C41) and
non-canonical pairing (C11-U35)".

LIMITS (read before using the result):
  * The text does not state the numbering convention (5'->3' on the ribozyme strand is assumed).
    So the check scans simple alternatives (reversed, complemented, reverse-complemented, shifts of
    up to +-10) and compares the best of them with a composition-preserving shuffle null.
  * The text gives only these 14 nucleotide identities (7 pairs). It cannot reconstruct the
    sequence; it can only contradict a candidate.
  * A candidate that matches few of the 14 identities under every alignment is NOT shown wrong in
    every convention; it is shown unsupported by the text, which is what an unverified figure reading
    needs to be told.
"""
import random

# nucleotide identities implied by the named pairs: position -> base
PAPER_CONSTRAINTS = {6: "G", 41: "C", 7: "G", 40: "C", 8: "C", 39: "G", 10: "G", 36: "C",
                     11: "C", 35: "U", 16: "U", 34: "A", 18: "G", 30: "C"}
PAPER_PAIRS = [(10, 36), (16, 34), (18, 30), (8, 39), (7, 40), (6, 41), (11, 35)]
_COMP = {"A": "U", "U": "A", "G": "C", "C": "G"}


def revcomp(s):
    return "".join(_COMP[c] for c in reversed(s))


TRANSFORMS = {
    "id": lambda s: s,
    "reverse": lambda s: s[::-1],
    "complement": lambda s: "".join(_COMP[c] for c in s),
    "revcomp": revcomp,
}


def identity_matches(seq, transform="id", offset=0):
    """Number of the 14 paper-stated identities reproduced when position p of the paper maps to
    position p+offset (1-based) of transform(seq)."""
    s = TRANSFORMS[transform](seq)
    n = 0
    for p, base in PAPER_CONSTRAINTS.items():
        k = p + offset - 1
        if 0 <= k < len(s) and s[k] == base:
            n += 1
    return n


def best_alignment(seq, max_shift=10):
    """(matches, transform, offset) maximising identity matches over 4 transforms x 2*max_shift+1 shifts."""
    best = (-1, None, None)
    for tn in TRANSFORMS:
        for off in range(-max_shift, max_shift + 1):
            m = identity_matches(seq, tn, off)
            if m > best[0]:
                best = (m, tn, off)
    return best


def shuffle_null(seq, n=1000, seed=0, max_shift=10):
    """Best-alignment score of n composition-preserving shuffles of seq (the chance level)."""
    rng = random.Random(seed)
    letters = list(seq)
    out = []
    for _ in range(n):
        rng.shuffle(letters)
        out.append(best_alignment("".join(letters), max_shift)[0])
    return out


# The text also says hexamers bind "the template region for the AU-rich apical loop (G25-C30, or
# A22-U27)": the first and last base of each 6-nt site on the template strand (strand not stated).
PAPER_SITES = {(22, 27): ("A", "U"), (25, 30): ("G", "C")}


def site_report(seq):
    """For each named hexamer site, does the (+) strand or its reverse complement (-) have the
    stated first and last base at those positions?"""
    out = {}
    for name, s in (("(+)", seq), ("(-)", revcomp(seq))):
        out[name] = {f"{a}-{b}": (s[a - 1], s[b - 1]) == ends for (a, b), ends in PAPER_SITES.items()}
    return out


def tiles(seq, blocks):
    """True if the concatenated blocks equal seq. Circular when seq was built from the blocks."""
    return "".join(blocks) == seq


def report(seq, n_null=1000, seed=0):
    no_shift = identity_matches(seq)
    best = best_alignment(seq)
    null = sorted(shuffle_null(seq, n_null, seed))
    q95 = null[int(0.95 * (len(null) - 1))]
    return dict(length=len(seq), no_shift_matches=no_shift, constraints=len(PAPER_CONSTRAINTS),
                best_alignment=best, null_q95=q95,
                p_best_ge=sum(1 for x in null if x >= best[0]) / len(null))


GPT_ROUND4_PLUS = "GCCCCCGAGAUCGGAAACAUUGAUGACUCGCAGGCGGCAAGGGGC"
GPT_ROUND4_BLOCKS = ["GCC", "CCC", "GAG", "AUC", "GGA", "AAC", "AUUGAU", "GAC", "UCG", "CAG", "GCG",
                     "GCA", "AGG", "GGC"]

if __name__ == "__main__":
    print(report(GPT_ROUND4_PLUS))
    print("hexamer-site end bases:", site_report(GPT_ROUND4_PLUS))
    print("tiles (circular):", tiles(GPT_ROUND4_PLUS, GPT_ROUND4_BLOCKS))
```

### ت‌۲) `analysis/dc_baseline.py` (اجرا: `python -m analysis.dc_baseline`، حدود ۴۵ ثانیه)

```python
"""D_C baseline for the toy multilevel model (GPT's round-4 falsifier).

    D_C = pbar_C(s <= 0.2) - pbar_C(s >= 0.8)

pbar_C = mean cooperator fraction over the last 150 of 300 cycles (the same window as the earlier
tables). For each seed, D_C is the mean over the low-s grid {0, 0.1, 0.2} minus the mean over the
high-s grid {0.8, 0.9, 1.0}, so each seed gives one paired value. The interval is a percentile
bootstrap over seeds.

LABEL: toy MODEL, arbitrary parameters (beta=1, cost=0.2, tau=3, K=400, mu=0.002). It says what the
toy expects; a larger model is compared against it. Power note: where cooperators fix for every s
(N0 = 2) D_C is ~0 by construction, so the criterion cannot reject the toy there.
"""
import numpy as np
from analysis import multilevel_sim as M

S_LOW = (0.0, 0.1, 0.2)
S_HIGH = (0.8, 0.9, 1.0)


def dc_for_seed(N0, seed, s_low=S_LOW, s_high=S_HIGH, **kw):
    lo = [M.summarise(M.simulate(N0=N0, s=s, seed=seed, **kw))["p_mean"] for s in s_low]
    hi = [M.summarise(M.simulate(N0=N0, s=s, seed=seed, **kw))["p_mean"] for s in s_high]
    return float(np.mean(lo) - np.mean(hi)), float(np.mean(lo)), float(np.mean(hi))


def dc_table(N0s=(2, 5, 10, 50), seeds=range(1, 31), B=2000, boot_seed=0, **kw):
    rng = np.random.default_rng(boot_seed)
    out = []
    for N0 in N0s:
        v = np.array([dc_for_seed(N0, sd, **kw) for sd in seeds])
        d = v[:, 0]
        boots = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(B)])
        out.append(dict(N0=N0, n_seeds=len(d), D_C=float(d.mean()), lo=float(np.percentile(boots, 2.5)),
                        hi=float(np.percentile(boots, 97.5)), p_low=float(v[:, 1].mean()),
                        p_high=float(v[:, 2].mean()), frac_seeds_Dgt0=float((d > 0.01).mean())))
    return out


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    print("N0  seeds   D_C     95% CI            p(s<=.2)  p(s>=.8)  seeds with D_C>0.01")
    for r in dc_table():
        print(f"{r['N0']:3d} {r['n_seeds']:5d} {r['D_C']:7.3f}  [{r['lo']:6.3f},{r['hi']:6.3f}]  "
              f"{r['p_low']:8.3f} {r['p_high']:9.3f}  {r['frac_seeds_Dgt0']:6.2f}")
```

**پایان پیام.**
